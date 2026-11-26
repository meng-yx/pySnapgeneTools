"""Score a sequence the way a synthesis vendor does, before paying to find out.

A gene synthesis quote comes back with a complexity verdict, and the complaints are rarely
about the exact repeats that :mod:`pysnapgene.design.repeats` removes. The expensive ones
are statistical: what *fraction* of the sequence sits in some short repeat, and whether two
regions are similar enough to recombine even though no long substring is shared. Two copies
of the same protein, codon-differentiated so that they share no run longer than 12 bp, are
still around 79 % identical base for base -- which a vendor reads as one long repeat.

The rules here are modelled on the complexity warnings Twist returns for gene fragments:

    High repeat density detected -- more than 15 % of your sequence is composed of small
    repeats (9 bp or longer).

    Direct repeat with >=68 C Tm -- direct repeats with a melting temperature at or over
    68 C increase the risk of recombination.

    Long, low homology repeat region detected.

    50bp windowed GC% is over 80% -- 1 instance.

    Repeat region detected -- 4 instances.

They are an approximation. The vendor's algorithm is not published, the thresholds here are
read off its messages, and a sequence that passes this check can still be quoted as complex.
What the check is good for is comparing two designs: a sequence that scores better here is
better by the same measures the vendor names.

The last two messages above are **measured**, not read off a datasheet. Twist returned them
for ``261103_SmBiT-TRIM21``, a 1133 bp sequence uploaded as a clonal gene into their
``pET-29b(+) NdeI_XhoI`` on 2026-11-03 and quoted medium complexity, orderable. The vendor
gave coordinates for every instance, and they place the report precisely:

* one 50 bp window over 80 % GC, reported at 1097-1146, which this module finds at 1097-1148
  -- the same window, two bases wider because overlapping windows are merged into one region.
  That is why :data:`Rules.max_window_gc` is 0.80 and not the 0.90 Twist's *complex gene*
  page quotes: the published figure describes a different product;
* four "Repeat region detected" instances at 25-43, 44-62, 1161-1176 and 1177-1192, which are
  **two** exact direct repeats listed once per copy: 19 bp and 16 bp, each a tandem pair.
  :func:`complexity_report` reproduces all four, as ``exact_repeat``, at exactly those spans.

Both calibrate :data:`Rules.max_exact_repeat`, which turns out to be a vendor limit after all
and not only the recombination one its comment claims: Twist's own message says ">=13bp", it
flagged 16 bp and 19 bp, and it did not flag a 12 bp repeat in the same sequence.

**The vendor scores the insert where it lands, not on its own.** Those coordinates only line
up in a frame that starts 43 bp upstream of the synthesised gene -- inside the vector -- and
both flagged repeats straddle the boundary: each had one copy in the upload and one in the
backbone. Scored alone, the upload breaks no repeat rule at all. See
:func:`pysnapgene.design.in_context`, which is the way to ask this question, and
``docs/design.md`` for how the two reports differ.

A coincidence worth recording, because it was briefly mistaken for a calibration: the same
sequence carries exactly four maximal exact direct repeats of at least 9 bp, so a count of
:func:`notices` also came to four. They are not the four the vendor listed, and none of them
appears in its report. A repeat that short is near chance level -- a random 1.1 kb sequence
carries about 2.4 of them -- so the vendor neither refuses nor mentions them. They come back
from :func:`notices` rather than :func:`complexity_report` for that reason; see
:data:`TWIST_QUIET` for the one line that promotes them to rules.

One calibration point is one calibration point. If a later order's report disagrees, it is
the thresholds here that are wrong, not the report.

**The second calibration point, 261113, disagreed.** Twist quoted
``F2_DCAF12L1_domain`` of the 261113 FKBP12 array -- 1154 bp, uploaded as a gene fragment
with no flanking sites -- "Complex", for two instances of *Direct repeat with >=68 C Tm* at
510-537 and 921-945. This module had reported **nothing**: no rule broken, and only 9-10 bp
notices. Three separate reasons, each sufficient on its own:

* :func:`homologous_regions` slides a window of exactly ``homology_window`` bp and skips
  every offset below it, so its detection floor was 100 bp. Twist works at 12-20 bp;
* it is ungapped. 510-537 *is* a real repeat -- of 208-230 -- but the two copies are
  different WD40 blades, so they differ in length and align only with codon-level indels.
  The docstring's defence of the ungapped scan ("two spellings of one protein stay in
  register") does not hold for two blades of one protein, which is the commoner case;
* ``max_repeat_tm`` was never enforced. It was read in one place, to append a phrase to a
  detail string, while the issue was emitted on identity either way. The rule named after
  the vendor's own message was the one rule this module did not apply.

:func:`near_repeats` answers the question those three got wrong, and ``max_repeat_tm`` is
now a rule. The repair pass then needed :data:`ISSUE_FLOOR` before it could act on any of
it, for the reason recorded there.

What is **not** reconciled: 921-945 has no partner this module can find at any frame shift,
on either strand, gapped or ungapped, down to 12 bp at 90 % identity, and the region's own
Tm is 63 C. Both the repeat *class* and the count line up; the second coordinate does not.
Treat 20 bp/0.80 as a conservative envelope around the vendor's criterion rather than a
reproduction of it.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from typing import NamedTuple

__all__ = [
    "Issue",
    "Rules",
    "LOCAL_KINDS",
    "WHOLE_SEQUENCE_KINDS",
    "TWIST_GENE_FRAGMENT",
    "TWIST_QUIET",
    "TWIST_DEREPEAT",
    "complexity_report",
    "notices",
    "repeat_density",
    "repeat_coverage",
    "exact_repeats",
    "homologous_regions",
    "Homology",
    "NearRepeat",
    "near_repeats",
    "duplex_tm",
    "nearest_neighbour_tm",
    "repeat_tm",
    "gc_fraction",
    "gc_extremes",
    "homopolymers",
    "score",
    "summarise",
    "ISSUE_FLOOR",
]


class Issue(NamedTuple):
    """One thing a vendor would complain about.

    ``start`` and ``end`` are 0-based, half-open, and bound the whole offending region --
    for a repeat, the first copy; ``partner`` gives the start of the second one, or -1
    where the issue is not a pair. ``value`` and ``limit`` are in the units named by
    ``kind``, so an issue can be ranked by how far over the line it is.
    """

    kind: str
    detail: str
    start: int
    end: int
    value: float
    limit: float
    partner: int = -1

    @property
    def excess(self) -> float:
        """How far past the limit, as a fraction of the limit. Negative means inside it."""
        if self.limit == 0:
            return self.value
        return (self.value - self.limit) / abs(self.limit)

    def __str__(self) -> str:
        where = f"{self.start + 1}-{self.end}"
        if self.partner >= 0:
            where += f" and {self.partner + 1}-{self.partner + (self.end - self.start)}"
        return f"{self.kind} at {where}: {self.detail}"


class Rules(NamedTuple):
    """Thresholds a synthesised sequence is held to.

    The defaults are :data:`TWIST_GENE_FRAGMENT`. Build your own to match another vendor,
    or to tighten one knob: ``TWIST_GENE_FRAGMENT._replace(max_repeat_density=0.12)``.
    """

    name: str = "Twist gene fragment"
    #: length the vendor will synthesise as one fragment
    min_length: int = 300
    max_length: int = 5000
    #: a repeat this long or longer counts towards the density figure, and is one of the
    #: "Repeat region detected" instances the vendor lists -- see :func:`notices`
    repeat_seed: int = 9
    #: fraction of bases allowed to sit inside such a repeat
    max_repeat_density: float = 0.15
    #: longest exact direct repeat allowed, in bp. Both a recombination limit and a vendor
    #: one: Twist's "Repeat region detected" message names 13 bp, and a measured report
    #: flagged 16 and 19 bp repeats while passing a 12 bp one
    max_exact_repeat: int = 13
    #: an inexact repeat is scored over a window this wide
    homology_window: int = 100
    #: and flagged at or above this identity within the window
    max_homology: float = 0.70
    #: shortest inexact repeat :func:`near_repeats` will report, in bp. The vendor works
    #: at this scale -- Twist's own tech note says to avoid repeats of >=20 bp -- while
    #: ``homology_window`` cannot see anything below 100 bp
    min_repeat_length: int = 20
    #: identity at or above which an inexact repeat of at least ``min_repeat_length`` is
    #: flagged, measured over the aligned columns rather than a fixed window.
    #:
    #: These two cannot do both of this module's jobs at once, and the split is
    #: :data:`TWIST_DEREPEAT`. A gapped local alignment anchored at every shared 8-mer
    #: always finds something, so the thresholds decide how much of that is signal. Over 40
    #: random 1.1 kb sequences, identity controls the rate and length barely matters:
    #: 18/0.75 fires on 12 of them, 20/0.75 on 11, 22/0.75 on 7, against 18/0.80 on 5,
    #: 20/0.80 on 3 and 22/0.80 on 2.
    #:
    #: The default is a *vendor model*, so it sits where chance mostly does not reach --
    #: 20 bp is the length Twist's own tech note names. The honest limit of that choice is
    #: that it **does not reach the repeat Twist actually flagged on 261113**, which is
    #: 23 bp at 78 % identity: at 1.1 kb, a repeat that weak is itself near chance level,
    #: so no identity threshold both catches it and leaves random DNA alone. Whatever the
    #: vendor measures to get "Tm >= 68 C", it is not this. Designing *away* from a flag
    #: the model cannot reproduce is the other job, and it wants looser thresholds than a
    #: prediction should ever use.
    max_near_identity: float = 0.80
    #: indels tolerated inside one inexact repeat. Two blades of a repeat-architecture
    #: protein differ in length, so their codons fall out of register
    max_repeat_gap: int = 3
    #: exact match that anchors one inexact-repeat alignment. Deliberately **not**
    #: ``repeat_seed``, which seeds the density figure: an inexact repeat is anchored by
    #: whatever short exact block survives inside it, and at 9 bp most are missed.
    #:
    #: This is the search's blind spot, inherited from :func:`homologous_regions` and worth
    #: stating plainly: **an offset is only examined when the two copies share an exact
    #: match this long**, so a repeat whose mismatches are evenly spread is invisible no
    #: matter how identical it is overall. 23/30 matches average a 3.75 bp run, so a 30 bp
    #: region at 77 % often carries no 8-mer at all -- and on 261113 exactly that hid a
    #: 30 bp, 77 %, 72 C repeat in ``F2_DCAF12L1_domain`` through a whole de-repeat pass.
    #: Dropping to 7 found it; 6 finds another 150 across the plate, most of them chance,
    #: and costs the repair four fragments it can no longer converge on. Hence 8 for the
    #: vendor model and 7 for :data:`TWIST_DEREPEAT`.
    repeat_anchor: int = 8
    #: a repeat duplex at or above this melting temperature is flagged. Enforced on
    #: inexact repeats via :func:`near_repeats`, using the nearest-neighbour
    #: :func:`repeat_tm` -- the long-duplex :func:`duplex_tm` never reaches it below 60 bp
    max_repeat_tm: float = 68.0
    #: GC over the whole sequence
    min_gc: float = 0.25
    max_gc: float = 0.65
    #: and over a sliding window, where vendors allow more local swing. The high end is
    #: measured -- Twist flagged a 50 bp window at 82 % -- and the low end is not: no order
    #: has come back complaining about one, so 0.10 is a guess kept deliberately loose.
    gc_window: int = 50
    min_window_gc: float = 0.10
    max_window_gc: float = 0.80
    #: longest run of a single base
    max_homopolymer: int = 13


#: Issue kinds that describe the sequence as a whole, so they belong to what is uploaded and
#: cannot be asked of a sequence spliced into a longer one.
WHOLE_SEQUENCE_KINDS = frozenset({"length", "repeat_density", "gc_global"})

#: Issue kinds that describe one place, and so can be attributed to a span -- which is what
#: makes it possible to say whether a vendor's complaint is about the insert or its junction.
LOCAL_KINDS = frozenset(
    {"exact_repeat", "near_repeat", "repeat_tm", "homology", "gc_window", "homopolymer"}
)


TWIST_GENE_FRAGMENT = Rules()

#: The same rules, with every repeat the vendor would merely *mention* promoted to a rule.
#:
#: Design against this and Twist's report should come back with nothing to say. It costs
#: codons and sometimes cannot be reached at all -- a 9 bp repeat inside a frozen cassette
#: is not removable, and at that length one can reappear as fast as another is broken -- so
#: it is a separate ruleset rather than the default. :func:`notices` is the cheaper way to
#: see the same list without holding the design to it.
TWIST_QUIET = Rules(
    name="Twist gene fragment, no notices",
    max_exact_repeat=Rules().repeat_seed - 1,
)

#: The same rules with the inexact-repeat search widened past what a vendor model should
#: claim, for designing *away* from a repeat flag rather than predicting one.
#:
#: Use this when a vendor has flagged a repeat the default rules do not reproduce -- which
#: is what happened on 261113, where Twist named a 23 bp, 78 %-identical repeat that
#: ``max_near_identity`` 0.80 does not reach. Rather than bend the vendor model around one
#: observation, design below it: 18 bp at 70 % is a clear margin under 23 bp at 78 %.
#:
#: The cost is small because the repair pass mostly converges. On the 92 fragments of the
#: 261113 order (39,541 bp) it reaches **91 of 92** clean for about 0.3 % of bases edited --
#: 88 edits at 20/0.70, 94 at 18/0.75, 121 at 18/0.70.
#:
#: The 92nd is worth knowing about, because it is the shape of the failure rather than a
#: tuning problem. ``SPAG6_trunc86`` is an armadillo-repeat protein, and two of its blades
#: (``ALSDIAKHSPELAQTVVDAG`` / ``ALSQVSKHSVDLAEMVVEAE``) force a DNA repeat that the repair
#: drives down *to* the threshold and no further, at every threshold from 0.70 to 0.75. Two
#: things conspire: on the limit an issue's excess is zero, so only :data:`ISSUE_FLOOR` is
#: at stake; and :func:`_best_window` widens to wherever the threshold still holds, so a
#: single codon swap relocates the window instead of removing it. Its
#: :func:`pysnapgene.design.build.identity_floor` is 0.574, so a better search would get
#: further -- this one reports the residue instead, which is the documented contract.
#:
#: What none of this buys is a prediction: these thresholds fire on random sequence, so a
#: report against them says "stricter than the vendor asked", never "the vendor will pass".
TWIST_DEREPEAT = Rules(
    name="Twist gene fragment, de-repeated",
    min_repeat_length=18,
    max_near_identity=0.70,
    repeat_anchor=7,
)


def gc_fraction(sequence: str) -> float:
    if not sequence:
        return 0.0
    sequence = sequence.upper()
    return (sequence.count("G") + sequence.count("C")) / len(sequence)


def duplex_tm(length: int, gc: float, identity: float = 1.0, *, salt: float = 0.05) -> float:
    """Melting temperature of a duplex ``length`` bp long, in Celsius.

    The long-duplex formula ``81.5 + 16.6 log10[Na+] + 0.41 %GC - 500/length``, with one
    degree subtracted per percent of mismatch, which is the usual rule of thumb for an
    imperfect duplex. It is an estimate: above ~50 bp a nearest-neighbour calculation is
    not applicable either, and vendors do not publish which formula they use.
    """
    if length <= 0:
        return float("nan")
    return 81.5 + 16.6 * math.log10(salt) + 0.41 * (100 * gc) - 500 / length - 100 * (1 - identity)


def repeat_coverage(sequence: str, seed: int) -> set[int]:
    """Every position that sits inside some exact direct repeat of at least ``seed`` bp.

    Both copies count, which is what "composed of small repeats" means: the whole of a
    duplicated stretch is repeat, not just its second appearance.
    """
    sequence = sequence.upper()
    if seed <= 0 or len(sequence) < seed:
        return set()
    positions: dict[str, list[int]] = {}
    for i in range(len(sequence) - seed + 1):
        positions.setdefault(sequence[i : i + seed], []).append(i)
    covered: set[int] = set()
    for starts in positions.values():
        if len(starts) < 2:
            continue
        for start in starts:
            covered.update(range(start, start + seed))
    return covered


def repeat_density(sequence: str, seed: int = 9) -> float:
    """Fraction of the sequence that sits inside an exact repeat of at least ``seed`` bp."""
    if not sequence:
        return 0.0
    return len(repeat_coverage(sequence, seed)) / len(sequence)


class Pair(NamedTuple):
    """An exact direct repeat: the same string at two positions."""

    length: int
    first: int
    second: int

    def motif(self, sequence: str) -> str:
        return sequence[self.first : self.first + self.length]


def exact_repeats(sequence: str, min_length: int = 9) -> list[Pair]:
    """Every maximal exact direct repeat pair of at least ``min_length`` bp, longest first.

    *Maximal* means extended as far as it goes in both directions, so a 30 bp repeat is
    reported once rather than as 22 overlapping 9-mers.
    """
    sequence = sequence.upper()
    if min_length <= 0 or len(sequence) < min_length:
        return []
    seeds: dict[str, list[int]] = {}
    for i in range(len(sequence) - min_length + 1):
        seeds.setdefault(sequence[i : i + min_length], []).append(i)
    found: set[Pair] = set()
    for starts in seeds.values():
        if len(starts) < 2:
            continue
        for a in range(len(starts)):
            for b in range(a + 1, len(starts)):
                i, j = starts[a], starts[b]
                left = 0
                while i - left > 0 and sequence[i - left - 1] == sequence[j - left - 1]:
                    left += 1
                right = min_length
                while j + right < len(sequence) and sequence[i + right] == sequence[j + right]:
                    right += 1
                found.add(Pair(right + left, i - left, j - left))
    return sorted(found, key=lambda pair: (-pair.length, pair.first, pair.second))


class Homology(NamedTuple):
    """Two regions similar enough to recombine, without being identical.

    ``offset`` is the distance between them, ``identity`` the fraction of matching bases
    over the window, and ``tm`` the estimated melting temperature of the duplex they would
    form.
    """

    first: int
    second: int
    length: int
    identity: float
    tm: float

    @property
    def offset(self) -> int:
        return self.second - self.first


_NN_LIMIT = 60

#: Nearest-neighbour thermodynamics, SantaLucia (1998) unified parameters, as
#: ``(dH kcal/mol, dS cal/mol/K)`` per stacked pair. Inlined rather than taken from
#: Biopython so that a Tm written into a DNA order cannot move with a dependency bump.
_NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
_NN_INIT_GC = (0.1, -2.8)
_NN_INIT_AT = (2.3, 4.1)


def nearest_neighbour_tm(
    sequence: str, *, salt: float = 0.05, strand: float = 2.5e-7
) -> float:
    """Melting temperature of a perfect duplex, by nearest-neighbour summation.

    The long-duplex formula in :func:`duplex_tm` subtracts ``500/length``, which removes
    20 C from a 25-mer and makes every short repeat look harmless; below ~60 bp this is
    the calculation that applies. ``strand`` is total strand concentration in M and
    ``salt`` is [Na+] in M, corrected by the SantaLucia (1998) 0.368 ln[Na+] term.

    Returns ``nan`` for a sequence shorter than 2 bp or carrying a non-ACGT base.
    """
    sequence = sequence.upper()
    if len(sequence) < 2 or any(base not in "ACGT" for base in sequence):
        return float("nan")
    first, last = sequence[0], sequence[-1]
    dh, ds = 0.0, 0.0
    for init in (first, last):
        extra = _NN_INIT_GC if init in "GC" else _NN_INIT_AT
        dh += extra[0]
        ds += extra[1]
    for i in range(len(sequence) - 1):
        step = _NN[sequence[i : i + 2]]
        dh += step[0]
        ds += step[1]
    # per-phosphate salt correction, then Tm = dH / (dS + R ln(Ct/4)) in Kelvin
    ds += 0.368 * (len(sequence) - 1) * math.log(max(salt, 1e-9))
    denominator = ds + 1.987 * math.log(max(strand, 1e-30) / 4)
    if denominator == 0:
        return float("nan")
    return (1000 * dh) / denominator - 273.15


def repeat_tm(sequence: str, identity: float = 1.0, *, salt: float = 0.05) -> float:
    """Melting temperature of the duplex a repeat would form with its partner.

    Nearest-neighbour below :data:`_NN_LIMIT` bp, the long-duplex formula above it, so one
    call is right at both scales. Mismatches cost one degree per percent, as in
    :func:`duplex_tm`; that is a rule of thumb, not a measurement.
    """
    sequence = sequence.upper()
    if not sequence:
        return float("nan")
    if len(sequence) <= _NN_LIMIT:
        base = nearest_neighbour_tm(sequence, salt=salt)
        if not math.isnan(base):
            return base - 100 * (1 - identity)
    return duplex_tm(len(sequence), gc_fraction(sequence), identity, salt=salt)


class NearRepeat(NamedTuple):
    """A direct repeat found with substitutions *and* indels allowed.

    ``first``/``second`` are the 0-based starts of the two copies and ``first_end``/
    ``second_end`` their half-open ends -- which differ in length when the alignment
    carries a gap. ``identity`` is over the aligned columns and ``gaps`` counts them.
    """

    first: int
    first_end: int
    second: int
    second_end: int
    identity: float
    tm: float
    gaps: int

    @property
    def length(self) -> int:
        """Length of the first copy, which is what an Issue span reports."""
        return self.first_end - self.first


def _banded_local(
    u: str, v: str, max_gap: int, *, match: int = 2, mismatch: int = -3, gap: int = -4
) -> list[tuple[int, int, bool]]:
    """Best local alignment of ``u`` and ``v`` within ``max_gap`` of the main diagonal.

    Returns the alignment as one ``(u_index, v_index, is_match)`` per column, left to
    right, with ``-1`` for the side a gap column consumes nothing from. The *path* rather
    than a summary, because the identity of the whole alignment is the wrong number to
    threshold on: a local alignment extends while it still pays, which with these scores is
    down to 60 % identity, so a short high-identity core comes back diluted by the mediocre
    flanks it dragged in. The caller windows the path instead -- see :func:`near_repeats`.

    Banding is what keeps this cheap enough to call from a repair loop: a repeat is a
    near-diagonal object, so only ``2*max_gap+1`` diagonals can hold one.
    """
    nu, nv = len(u), len(v)
    neg = float("-inf")
    h: dict[tuple[int, int], float] = {}
    trace: dict[tuple[int, int], int] = {}
    for i in range(nu + 1):
        if abs(i) <= max_gap:
            h[(i, 0)] = 0.0
    for j in range(nv + 1):
        if abs(j) <= max_gap:
            h[(0, j)] = 0.0
    best, best_cell = 0.0, (0, 0)
    for i in range(1, nu + 1):
        for j in range(max(1, i - max_gap), min(nv, i + max_gap) + 1):
            diagonal = h.get((i - 1, j - 1), neg) + (match if u[i - 1] == v[j - 1] else mismatch)
            up = h.get((i - 1, j), neg) + gap
            left = h.get((i, j - 1), neg) + gap
            value = max(0.0, diagonal, up, left)
            h[(i, j)] = value
            if value == 0.0:
                trace[(i, j)] = 0
            elif value == diagonal:
                trace[(i, j)] = 1
            elif value == up:
                trace[(i, j)] = 2
            else:
                trace[(i, j)] = 3
            if value > best:
                best, best_cell = value, (i, j)
    i, j = best_cell
    path: list[tuple[int, int, bool]] = []
    while i > 0 and j > 0 and trace.get((i, j), 0):
        step = trace[(i, j)]
        if step == 1:
            path.append((i - 1, j - 1, u[i - 1] == v[j - 1]))
            i -= 1
            j -= 1
        elif step == 2:
            path.append((i - 1, -1, False))
            i -= 1
        else:
            path.append((-1, j - 1, False))
            j -= 1
    path.reverse()
    return path


def _anchor_pairs(sequence: str, seed: int) -> list[Pair]:
    """Seed matches that can anchor an inexact-repeat search, longest first.

    Deliberately not :func:`exact_repeats`, which reports *every* pair of copies. That is
    quadratic in the number of copies, so a homopolymer or a tandem array becomes tens of
    thousands of anchors all describing one repeat. Consecutive copies are enough here:
    the alignment extends outwards from its anchor, and a wider repeat subsumes a
    narrower one, so the pairs this skips are recovered as part of the pairs it keeps.
    """
    length = len(sequence)
    if seed <= 0 or length < seed:
        return []
    positions: dict[str, list[int]] = {}
    for i in range(length - seed + 1):
        positions.setdefault(sequence[i : i + seed], []).append(i)
    out: list[Pair] = []
    for starts in positions.values():
        if len(starts) < 2:
            continue
        for first, second in zip(starts, starts[1:]):
            right = seed
            while second + right < length and sequence[first + right] == sequence[second + right]:
                right += 1
            left = 0
            while first - left > 0 and sequence[first - left - 1] == sequence[second - left - 1]:
                left += 1
            out.append(Pair(right + left, first - left, second - left))
    out.sort(key=lambda pair: (-pair.length, pair.first, pair.second))
    return out


def _best_window(
    path: list[tuple[int, int, bool]], min_length: int, min_identity: float
) -> tuple[int, int, int] | None:
    """The widest stretch of ``path`` holding ``min_identity`` over >=``min_length`` columns.

    Returns ``(start, end, matches)`` in path columns, or None when no such stretch exists.

    Thresholding the whole local alignment is wrong, and this is the fix. The aligner
    extends while extension still pays, which at match 2 / mismatch -3 means down to 60 %
    identity -- so a 20 bp core at 80 % drags in 20 bp of 60 % flank and comes back as 40 bp
    at 70 %, under any threshold worth setting. Measured on the 261113 order: seven windows
    of 18-35 bp at 75-77 % identity, which is the class the vendor flagged, survived a pass
    that reported nothing, purely because their extensions diluted them.

    So: find the best ``min_length`` window first, then widen it only while the whole window
    still holds the threshold.
    """
    columns = len(path)
    if columns < min_length:
        return None
    prefix = [0]
    for _, _, is_match in path:
        prefix.append(prefix[-1] + is_match)

    def matches(lo: int, hi: int) -> int:
        return prefix[hi] - prefix[lo]

    best_lo, best_hits = None, -1
    for lo in range(columns - min_length + 1):
        hits = matches(lo, lo + min_length)
        if hits > best_hits:
            best_lo, best_hits = lo, hits
    assert best_lo is not None
    if best_hits < min_identity * min_length:
        return None
    lo, hi = best_lo, best_lo + min_length
    widened = True
    while widened:
        widened = False
        for new_lo, new_hi in ((lo - 1, hi), (lo, hi + 1)):
            if new_lo < 0 or new_hi > columns:
                continue
            if matches(new_lo, new_hi) >= min_identity * (new_hi - new_lo):
                lo, hi, widened = new_lo, new_hi, True
                break
    return lo, hi, matches(lo, hi)


def near_repeats(
    sequence: str,
    *,
    min_length: int = 20,
    min_identity: float = 0.80,
    seed: int = 8,
    max_gap: int = 3,
    pad: int = 60,
) -> list[NearRepeat]:
    """Direct repeats allowing substitutions **and** indels, at any length.

    :func:`homologous_regions` answers a different question -- it slides a fixed window,
    so it cannot see a repeat shorter than that window, and it is ungapped, so it cannot
    see one whose copies have fallen out of register. Both limits matter for real designs:
    a vendor flags repeats from about 12-20 bp, and two blades of a repeat-architecture
    protein (WD40, HEAT, ankyrin, LRR, TPR) align with codon-level indels because the
    blades themselves differ in length.

    Every maximal exact ``seed``-mer pair anchors one banded local alignment, extended
    ``pad`` bases either side, so the cost is set by the number of anchors rather than by
    the length of the sequence.
    """
    sequence = sequence.upper()
    length = len(sequence)
    if length < min_length or min_length <= 0:
        return []
    kept: list[NearRepeat] = []

    def already_covered(first: int, second: int, span: int) -> bool:
        """Whether an accepted hit already spans both copies this anchor sits in.

        Checked *before* the alignment, not after. A homopolymer or a tandem array shares
        its seed with itself hundreds of times, and every one of those pairs describes the
        same repeat; without this the search runs one dynamic program per pair.
        """
        return any(
            first >= hit.first
            and first + span <= hit.first_end
            and second >= hit.second
            and second + span <= hit.second_end
            for hit in kept
        )

    # (diagonal, neighbourhood) of every anchor already aligned. An accepted hit is
    # caught by ``already_covered``, but a *rejected* one leaves nothing behind, and a
    # tandem array offers hundreds of anchors on one diagonal that all reduce to the same
    # alignment -- so the examined set, not just the kept set, is what bounds the work.
    seen: set[tuple[int, int]] = set()
    for anchor in _anchor_pairs(sequence, seed):
        bucket = (anchor.second - anchor.first, anchor.first // max(pad, 1))
        if bucket in seen:
            continue
        seen.add(bucket)
        if already_covered(anchor.first, anchor.second, anchor.length):
            continue
        left = min(pad, anchor.first, anchor.second)
        right = min(pad, length - (anchor.first + anchor.length),
                    length - (anchor.second + anchor.length))
        span = anchor.length + left + right
        u_at, v_at = anchor.first - left, anchor.second - left
        if v_at <= u_at:
            continue
        path = _banded_local(
            sequence[u_at : u_at + span], sequence[v_at : v_at + span], max_gap
        )
        window = _best_window(path, min_length, min_identity)
        if window is None:
            continue
        lo, hi, matches = window
        columns = hi - lo
        us = [c[0] for c in path[lo:hi] if c[0] >= 0]
        vs = [c[1] for c in path[lo:hi] if c[1] >= 0]
        if not us or not vs:
            continue
        first, first_end = u_at + us[0], u_at + us[-1] + 1
        second, second_end = v_at + vs[0], v_at + vs[-1] + 1
        if first_end - first < min_length or second_end - second < min_length:
            continue
        if second < first_end:
            continue  # the two copies overlap; one stretch, not two
        identity = matches / columns
        if any(
            first >= hit.first
            and first_end <= hit.first_end
            and second >= hit.second
            and second_end <= hit.second_end
            for hit in kept
        ):
            continue
        kept.append(
            NearRepeat(
                first,
                first_end,
                second,
                second_end,
                identity,
                repeat_tm(sequence[first:first_end], identity),
                2 * columns - (first_end - first) - (second_end - second),
            )
        )
    return sorted(kept, key=lambda h: (-h.tm, -h.length, h.first))


def homologous_regions(
    sequence: str,
    *,
    window: int = 100,
    min_identity: float = 0.70,
    seed: int = 9,
    step: int = 3,
) -> list[Homology]:
    """Inexact direct repeats: windows of ``sequence`` that are similar but not identical.

    Two copies of one protein, spelled with different codons, share no long substring and
    are still ~79 % identical base for base. That is invisible to an exact-repeat search
    and is exactly what a vendor flags as a long repeat region, so it is searched for
    differently: every offset carrying at least one shared ``seed``-mer is scanned as an
    ungapped diagonal, and each run of windows at or above ``min_identity`` is reported
    once, as its widest extent with the identity of its best window.

    Two limitations, both deliberate. The scan is **ungapped**, which is right for two
    spellings of one protein -- they stay in register -- and wrong for two homologous genes
    that do not. And an offset is only examined when some exact ``seed``-mer is shared, so
    homology spread evenly enough to leave no seed is missed: lower ``seed`` to find it, at
    a cost in speed, since every extra offset is another pass over the sequence.
    """
    sequence = sequence.upper()
    length = len(sequence)
    if length < window or window <= 0:
        return []
    positions: dict[str, list[int]] = {}
    for i in range(length - seed + 1):
        positions.setdefault(sequence[i : i + seed], []).append(i)
    offsets: set[int] = set()
    for starts in positions.values():
        if len(starts) < 2:
            continue
        for a in range(len(starts)):
            for b in range(a + 1, len(starts)):
                offsets.add(starts[b] - starts[a])

    found: list[Homology] = []
    for offset in sorted(o for o in offsets if o >= window):
        matches = [1 if sequence[i] == sequence[i + offset] else 0 for i in range(length - offset)]
        if len(matches) < window:
            continue
        running = sum(matches[:window])
        best: tuple[int, int, int] | None = None  # start, end, best count
        for i in range(len(matches) - window + 1):
            if i:
                running += matches[i + window - 1] - matches[i - 1]
            above = running >= min_identity * window
            if above and best is None:
                best = (i, i + window, running)
            elif above and best is not None:
                best = (best[0], i + window, max(best[2], running))
            elif not above and best is not None:
                found.append(_homology(sequence, best, offset, window))
                best = None
        if best is not None:
            found.append(_homology(sequence, best, offset, window))
    found.sort(key=lambda h: (-h.tm, -h.length, h.first))
    # one offset can produce several runs; keep them, but drop a run contained in another
    kept: list[Homology] = []
    for hit in found:
        if any(
            other.offset == hit.offset
            and other.first <= hit.first
            and other.first + other.length >= hit.first + hit.length
            for other in kept
        ):
            continue
        kept.append(hit)
    return kept


def _homology(sequence: str, run: tuple[int, int, int], offset: int, window: int) -> Homology:
    start, end, best_count = run
    region = sequence[start:end]
    identity = best_count / window
    return Homology(
        first=start,
        second=start + offset,
        length=end - start,
        identity=identity,
        tm=duplex_tm(min(end - start, window), gc_fraction(region), identity),
    )


def gc_extremes(sequence: str, window: int, low: float, high: float) -> list[tuple[int, float]]:
    """Windows whose GC falls outside ``low``-``high``, as ``(start, gc)``."""
    sequence = sequence.upper()
    if len(sequence) < window or window <= 0:
        return []
    count = sum(1 for base in sequence[:window] if base in "GC")
    out: list[tuple[int, float]] = []
    for i in range(len(sequence) - window + 1):
        if i:
            count += (sequence[i + window - 1] in "GC") - (sequence[i - 1] in "GC")
        gc = count / window
        if gc < low or gc > high:
            out.append((i, gc))
    return out


def _merge_windows(windows: list[tuple[int, float]], width: int) -> list[tuple[int, int, float]]:
    """Collapse overlapping flagged windows into regions, keeping the worst value.

    A sliding window reports the same GC-rich stretch once per offset; a reader wants the
    stretch, and a repair wants one target rather than forty.
    """
    merged: list[tuple[int, int, float]] = []
    for start, value in windows:
        if merged and start <= merged[-1][1]:
            first, last, worst = merged[-1]
            keep = worst if abs(worst - 0.5) >= abs(value - 0.5) else value
            merged[-1] = (first, max(last, start + width), keep)
        else:
            merged.append((start, start + width, value))
    return merged


def homopolymers(sequence: str, max_run: int) -> list[tuple[int, int, str]]:
    """Runs of a single base longer than ``max_run``, as ``(start, length, base)``."""
    sequence = sequence.upper()
    out: list[tuple[int, int, str]] = []
    start = 0
    for i in range(1, len(sequence) + 1):
        if i == len(sequence) or sequence[i] != sequence[start]:
            if i - start > max_run:
                out.append((start, i - start, sequence[start]))
            start = i
    return out


def complexity_report(
    sequence: str,
    rules: Rules = TWIST_GENE_FRAGMENT,
    *,
    ignore: Iterable[str] = (),
) -> list[Issue]:
    """Everything in ``sequence`` that breaks ``rules``, worst first.

    ``ignore`` drops whole issue kinds, for the case where one of them is a deliberate
    part of the design -- a vendor's length limit does not apply to a sequence that will
    be ordered in pieces, for instance.
    """
    sequence = sequence.upper()
    skip = set(ignore)
    issues: list[Issue] = []

    def add(issue: Issue) -> None:
        if issue.kind not in skip:
            issues.append(issue)

    length = len(sequence)
    if length < rules.min_length:
        add(
            Issue(
                "length",
                f"{length} bp is below the {rules.min_length} bp minimum",
                0,
                length,
                rules.min_length - length,
                0,
            )
        )
    if length > rules.max_length:
        add(
            Issue(
                "length",
                f"{length} bp is above the {rules.max_length} bp maximum",
                0,
                length,
                length,
                rules.max_length,
            )
        )

    density = repeat_density(sequence, rules.repeat_seed)
    if density > rules.max_repeat_density:
        add(
            Issue(
                "repeat_density",
                f"{100 * density:.1f} % of the sequence sits in a repeat of "
                f">={rules.repeat_seed} bp (limit {100 * rules.max_repeat_density:.0f} %)",
                0,
                length,
                density,
                rules.max_repeat_density,
            )
        )

    for pair in exact_repeats(sequence, rules.max_exact_repeat + 1):
        motif = pair.motif(sequence)
        add(
            Issue(
                "exact_repeat",
                f"{pair.length} bp exact direct repeat, Tm {repeat_tm(motif):.0f} C",
                pair.first,
                pair.first + pair.length,
                pair.length,
                rules.max_exact_repeat,
                partner=pair.second,
            )
        )

    # Inexact repeats, gaps allowed, at vendor scale. Two rules come off one search: the
    # length-and-identity one, and the Tm one whose wording the vendor's own message uses.
    for hit in near_repeats(
        sequence,
        min_length=rules.min_repeat_length,
        min_identity=rules.max_near_identity,
        seed=min(rules.repeat_anchor, rules.min_repeat_length),
        max_gap=rules.max_repeat_gap,
    ):
        if hit.identity >= 1.0 and hit.length > rules.max_exact_repeat:
            continue  # already reported as exact_repeat; one repeat, one issue
        gapped = f", {hit.gaps} gap(s)" if hit.gaps else ""
        where = f"{hit.second + 1}-{hit.second_end}"
        add(
            Issue(
                "near_repeat",
                f"{hit.length} bp direct repeat {100 * hit.identity:.0f} % identical to "
                f"{where}{gapped}, Tm {hit.tm:.0f} C",
                hit.first,
                hit.first_end,
                hit.identity,
                rules.max_near_identity,
                partner=hit.second,
            )
        )
        if hit.tm >= rules.max_repeat_tm:
            add(
                Issue(
                    "repeat_tm",
                    f"direct repeat with Tm {hit.tm:.0f} C "
                    f"(>={rules.max_repeat_tm:.0f} C), {hit.length} bp against {where}",
                    hit.first,
                    hit.first_end,
                    hit.tm,
                    rules.max_repeat_tm,
                    partner=hit.second,
                )
            )

    for hit in homologous_regions(
        sequence,
        window=rules.homology_window,
        min_identity=rules.max_homology,
        seed=rules.repeat_seed,
    ):
        over_tm = hit.tm >= rules.max_repeat_tm
        add(
            Issue(
                "homology",
                f"{hit.length} bp region {100 * hit.identity:.0f} % identical to the one "
                f"{hit.offset} bp away, Tm {hit.tm:.0f} C"
                + (" -- over the Tm limit" if over_tm else ""),
                hit.first,
                hit.first + hit.length,
                hit.identity,
                rules.max_homology,
                partner=hit.second,
            )
        )

    gc = gc_fraction(sequence)
    if not rules.min_gc <= gc <= rules.max_gc:
        add(
            Issue(
                "gc_global",
                f"overall GC {100 * gc:.1f} %",
                0,
                length,
                gc,
                rules.max_gc if gc > rules.max_gc else rules.min_gc,
            )
        )
    for first, last, worst in _merge_windows(
        gc_extremes(sequence, rules.gc_window, rules.min_window_gc, rules.max_window_gc),
        rules.gc_window,
    ):
        add(
            Issue(
                "gc_window",
                f"GC reaches {100 * worst:.0f} % in a {rules.gc_window} bp window",
                first,
                last,
                worst,
                rules.max_window_gc if worst > rules.max_window_gc else rules.min_window_gc,
            )
        )

    for start, run, base in homopolymers(sequence, rules.max_homopolymer):
        add(Issue("homopolymer", f"{run} x {base}", start, start + run, run, rules.max_homopolymer))

    issues.sort(key=lambda issue: (-issue.excess, issue.kind, issue.start))
    return issues


def notices(sequence: str, rules: Rules = TWIST_GENE_FRAGMENT) -> list[Issue]:
    """What the vendor will *mention* about ``sequence`` without holding it against you.

    Twist's report lists every exact direct repeat of at least ``rules.repeat_seed`` bp as a
    "Repeat region detected" instance, and still quotes the sequence as orderable. At 9 bp
    those are near chance level -- about 2.4 of them in a random 1.1 kb -- so they do not
    belong in :func:`complexity_report`, which answers "is a rule broken", nor in
    :func:`score`, which a repair pass minimises. They belong in the order record: when a
    report says four and this says four, the two are talking about the same sequence, and
    when it says five there is something in the design that was not there before.

    Repeats long enough to break ``rules.max_exact_repeat`` are left out, because
    :func:`complexity_report` already has them. Under :data:`TWIST_QUIET` that is every
    repeat, so this comes back empty and the report carries the lot.
    """
    sequence = sequence.upper()
    out: list[Issue] = []
    for pair in exact_repeats(sequence, rules.repeat_seed):
        if pair.length > rules.max_exact_repeat:
            continue
        motif = pair.motif(sequence)
        out.append(
            Issue(
                "repeat_region",
                f"{pair.length} bp exact direct repeat {motif}, Tm "
                f"{duplex_tm(pair.length, gc_fraction(motif)):.0f} C",
                pair.first,
                pair.first + pair.length,
                pair.length,
                rules.repeat_seed,
                partner=pair.second,
            )
        )
    return out


def _gc_pressure(sequence: str, rules: Rules) -> float:
    """Summed excess of every offending GC window, not just the worst one per region.

    :func:`complexity_report` merges a run of offending windows into one issue carrying the
    worst value, which is what a reader wants. A repair pass wants the opposite: a region
    whose worst window is 82 % usually has several at 82 %, so swapping one codon leaves the
    worst value untouched, the score unchanged, and the repair believes it is stuck one base
    short of clearing the rule. Counting window by window makes every swap that lowers the
    GC anywhere in the region show up, which is what lets it get all the way out.
    """
    total = 0.0
    for _, gc in gc_extremes(sequence, rules.gc_window, rules.min_window_gc, rules.max_window_gc):
        limit = rules.max_window_gc if gc > rules.max_window_gc else rules.min_window_gc
        total += abs(gc - limit) / abs(limit) if limit else abs(gc - limit)
    return total


#: Charged once per reported issue, on top of its excess.
#:
#: Without it an issue sitting *exactly* on its limit has zero excess, so it is reported
#: and is simultaneously invisible to :func:`pysnapgene.design.build.fix_complexity`,
#: which only accepts a swap that lowers the total -- a boundary issue could be named but
#: never repaired. Measured: an inexact repeat at exactly ``max_near_identity`` survived
#: every repair round until this term existed. Small enough that it never outranks a real
#: excess, large enough to beat the loop's 1e-12 tolerance.
#:
#: The size matters in both directions. At 0.01 it *exceeds* what one codon swap buys on a
#: long homology -- 3 bases of 465 is 0.009 of excess -- so any swap that broke up a 465 bp
#: 82 %-identical region while creating one short repeat was rejected, and the repair
#: deadlocked on the hardest case it has: a tandem duplication of one peptide.
ISSUE_FLOOR = 0.001


def score(
    sequence: str, rules: Rules = TWIST_GENE_FRAGMENT, *, ignore: Iterable[str] = ()
) -> float:
    """One number for how badly ``sequence`` breaks ``rules``; 0 is clean.

    The sum of every issue's excess over its limit plus :data:`ISSUE_FLOOR` apiece, so any
    repair that removes or shrinks an issue is an improvement by at least one of the
    vendor's own measures. Comparable only between sequences checked against the same
    rules.

    GC windows are the one exception to "one issue, one term": they are counted window by
    window rather than once per merged region, for the reason in :func:`_gc_pressure`. The
    sum is still zero exactly when no window offends.
    """
    skip = set(ignore)
    total = sum(
        max(issue.excess, 0.0) + ISSUE_FLOOR
        for issue in complexity_report(sequence, rules, ignore=ignore)
        if issue.kind != "gc_window"
    )
    if "gc_window" not in skip:
        total += _gc_pressure(sequence.upper(), rules)
    return total


def summarise(
    sequence: str,
    rules: Rules = TWIST_GENE_FRAGMENT,
    *,
    ignore: Iterable[str] = (),
    show_notices: bool = True,
) -> str:
    """A short human-readable verdict, for printing in a notebook.

    Rules broken first, then -- unless ``show_notices`` is off -- what the vendor will
    mention anyway, counted the way its report counts it, so the two can be compared line
    for line before the order is placed.
    """
    issues = complexity_report(sequence, rules, ignore=ignore)
    if issues:
        lines = [f"{len(sequence)} bp, {len(issues)} issue(s) against {rules.name}:"]
        lines += [f"  {issue}" for issue in issues]
    else:
        lines = [f"{len(sequence)} bp, clean against {rules.name}"]
    mentioned = notices(sequence, rules) if show_notices else []
    if mentioned:
        lines.append(f"{len(mentioned)} thing(s) the vendor will mention but allow:")
        lines += [f"  {issue}" for issue in mentioned]
    return "\n".join(lines)
