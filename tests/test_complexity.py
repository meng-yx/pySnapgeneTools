"""Vendor-style complexity checks.

The sequences here are planted: a known repeat at a known offset, a known GC island, a
known homopolymer. A checker that cannot find what was deliberately put in front of it is
no use on a real construct.
"""

from __future__ import annotations

import math
import random

import pytest

from pysnapgene.design import (
    ISSUE_FLOOR,
    TWIST_GENE_FRAGMENT,
    TWIST_QUIET,
    complexity_report,
    duplex_tm,
    exact_repeats,
    gc_fraction,
    homologous_regions,
    homopolymers,
    near_repeats,
    nearest_neighbour_tm,
    notices,
    repeat_density,
    repeat_tm,
    score,
    summarise,
)
from pysnapgene.design.complexity import Issue, gc_extremes, repeat_coverage


def _random_dna(length: int, seed: int, gc: float = 0.5) -> str:
    rng = random.Random(seed)
    weights = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ATGC", weights=weights, k=length))


def test_repeat_density_counts_both_copies():
    block = _random_dna(30, 1)
    sequence = block + _random_dna(40, 2) + block
    covered = repeat_coverage(sequence, 9)
    assert len(covered) == 60, "both copies of a 30 bp block are repeat"
    assert repeat_density(sequence, 9) == 60 / len(sequence)


def test_random_sequence_has_little_repeat():
    assert repeat_density(_random_dna(1500, 3), 9) < 0.05


def test_exact_repeats_are_maximal():
    block = _random_dna(25, 4)
    sequence = _random_dna(50, 5) + block + _random_dna(60, 6) + block + _random_dna(50, 7)
    hits = exact_repeats(sequence, 9)
    assert hits[0].length == 25, "a 25 bp repeat should be reported once, at full length"
    assert hits[0].motif(sequence) == block


def test_homologous_regions_finds_an_inexact_repeat():
    rng = random.Random(8)
    original = _random_dna(300, 9)
    # 85 % identical: change one base in six
    mutated = "".join(rng.choice("ATGC") if rng.random() < 0.15 else base for base in original)
    sequence = original + _random_dna(200, 10) + mutated
    hits = homologous_regions(sequence, window=100, min_identity=0.70)
    assert hits, "an 85 % identical 300 bp region should be found"
    best = hits[0]
    assert best.offset == 500
    assert 0.70 <= best.identity <= 1.0
    assert best.length >= 100


def test_homologous_regions_ignores_unrelated_sequence():
    sequence = _random_dna(800, 11)
    assert homologous_regions(sequence, window=100, min_identity=0.70) == []


def test_homology_is_invisible_to_an_exact_search():
    """The case this module exists for: no long substring, still one long repeat."""
    rng = random.Random(12)
    original = _random_dna(400, 13)
    # 80 % identity, mutated at random positions as real codon divergence is
    mutated = "".join(
        rng.choice([b for b in "ATGC" if b != base]) if rng.random() < 0.20 else base
        for base in original
    )
    sequence = original + mutated
    assert not exact_repeats(sequence, 30), "no exact repeat anywhere near the region length"
    hits = homologous_regions(sequence, window=100, min_identity=0.70)
    assert hits and hits[0].offset == 400
    assert hits[0].identity >= 0.70


def test_homology_search_needs_a_shared_seed():
    """A documented blind spot, asserted so it cannot change silently.

    Offsets are found by exact k-mer seeds. Divergence spread perfectly evenly -- every
    fifth base changed -- leaves no 9-mer in common, and the region is missed although it
    is 80 % identical. Real codon divergence is irregular and does leave seeds; a sequence
    engineered to avoid them needs a smaller ``seed``, at a cost in speed.
    """
    original = _random_dna(400, 13)
    even = "".join(
        ("A" if base != "A" else "C") if i % 5 == 0 else base for i, base in enumerate(original)
    )
    sequence = original + even
    assert homologous_regions(sequence, window=100, min_identity=0.70) == []
    assert homologous_regions(sequence, window=100, min_identity=0.70, seed=4)


def test_duplex_tm_rises_with_length_and_gc_and_falls_with_mismatch():
    assert duplex_tm(100, 0.5) > duplex_tm(20, 0.5)
    assert duplex_tm(100, 0.7) > duplex_tm(100, 0.4)
    assert duplex_tm(100, 0.5, identity=0.8) < duplex_tm(100, 0.5)


def test_gc_windows_are_merged_into_regions():
    sequence = _random_dna(100, 14, gc=0.5) + "GC" * 40 + _random_dna(100, 15, gc=0.5)
    flagged = gc_extremes(sequence, 50, 0.10, 0.90)
    assert flagged, "a 80 bp GC island should break a 90 % window limit"
    issues = [i for i in complexity_report(sequence) if i.kind == "gc_window"]
    assert len(issues) == 1, "overlapping windows over one island are one issue"
    assert issues[0].start <= 100 < issues[0].end


def test_homopolymers():
    assert homopolymers("AAAA" + "T" * 15 + "GG", 13) == [(4, 15, "T")]
    assert homopolymers("A" * 13, 13) == []


def test_gc_fraction():
    assert gc_fraction("GGCC") == 1.0
    assert gc_fraction("ATAT") == 0.0
    assert gc_fraction("") == 0.0


def test_a_clean_sequence_scores_zero():
    sequence = _random_dna(1000, 16)
    assert complexity_report(sequence) == []
    assert score(sequence) == 0.0


def test_report_names_the_rule_and_ranks_by_excess():
    block = _random_dna(40, 17)
    sequence = (block + _random_dna(30, 18)) * 6  # heavily repetitive
    issues = complexity_report(sequence)
    kinds = {issue.kind for issue in issues}
    assert {"repeat_density", "exact_repeat"} <= kinds
    assert [i.excess for i in issues] == sorted((i.excess for i in issues), reverse=True)
    assert score(sequence) > 0


def test_ignore_drops_a_kind():
    short = _random_dna(100, 19)
    assert any(i.kind == "length" for i in complexity_report(short))
    assert not any(i.kind == "length" for i in complexity_report(short, ignore=["length"]))


def test_rules_can_be_tightened():
    sequence = _random_dna(1000, 20)
    strict = TWIST_GENE_FRAGMENT._replace(max_repeat_density=0.0)
    assert complexity_report(sequence) == []
    assert any(i.kind == "repeat_density" for i in complexity_report(sequence, strict))


def test_issue_str_names_both_copies():
    block = _random_dna(30, 21)
    sequence = block + _random_dna(400, 22) + block
    issue = next(i for i in complexity_report(sequence) if i.kind == "exact_repeat")
    assert "and" in str(issue)
    assert issue.partner > issue.start


def _planted(block: str, seed: int) -> tuple[str, int, int]:
    """``block`` twice in a background just long enough to clear the length floor.

    Short on purpose: a 1 kb random background carries a chance 9 bp repeat of its own
    about a quarter of the time, and these tests are about the planted one. Returned with
    the two copies' positions -- a reported repeat is *maximal*, so it can run a base or
    two further than the block where the background happens to agree, and the tests look
    for the hit covering a planted copy rather than one matching it exactly.
    """
    left = _random_dna(160, seed)
    middle = _random_dna(100, seed + 1)
    right = _random_dna(60, seed + 2)
    sequence = left + block + middle + block + right
    return sequence, len(left), len(left + block + middle)


def _covering(hits, position):
    return next(hit for hit in hits if hit.start <= position < hit.end)


def test_a_short_repeat_is_a_notice_not_a_rule_broken():
    """Twist lists every repeat from 9 bp up and still quotes the sequence as orderable."""
    sequence, first, second = _planted(_random_dna(10, 23), 24)
    assert all(i.kind == "repeat_region" for i in notices(sequence))
    hit = _covering(notices(sequence), first)
    assert hit.value >= 10 and hit.limit == TWIST_GENE_FRAGMENT.repeat_seed
    assert hit.partner <= second < hit.partner + (hit.end - hit.start)
    assert not any(i.kind in {"repeat_region", "exact_repeat"} for i in complexity_report(sequence))
    assert score(sequence) == 0.0, "a notice must not look like a rule to a repair pass"


def test_a_repeat_over_the_hard_limit_is_an_issue_and_not_also_a_notice():
    sequence, first, _ = _planted(_random_dna(20, 27), 28)
    issue = _covering([i for i in complexity_report(sequence) if i.kind == "exact_repeat"], first)
    assert issue.value >= 20
    assert not any(i.start <= first < i.end for i in notices(sequence)), "not counted twice"


def test_quiet_rules_promote_every_notice_to_an_issue():
    sequence, first, _ = _planted(_random_dna(10, 31), 32)
    assert notices(sequence, TWIST_QUIET) == []
    promoted = [i for i in complexity_report(sequence, TWIST_QUIET) if i.kind == "exact_repeat"]
    assert _covering(promoted, first).value >= 10
    assert score(sequence, TWIST_QUIET) > 0


def test_the_windowed_gc_limit_is_eighty_percent():
    """Calibration, from the one order whose report we have -- see the module docstring.

    Twist called out a 50 bp window at 82 % GC. Loosening this knob back to the 0.90 its
    complex-gene page quotes would silence a warning a real order received, so the test
    checks both directions: 83 % is flagged here, and is not flagged at 0.90.
    """
    assert TWIST_GENE_FRAGMENT.gc_window == 50
    hot = "GGCGGCGGTAGC" * 5  # 83 % GC: over Twist's limit, under the published one
    sequence = _random_dna(160, 35) + hot + _random_dna(160, 36)
    flagged = [i for i in complexity_report(sequence) if i.kind == "gc_window"]
    assert flagged, "an 83 % window must be flagged"
    assert 0.80 < max(i.value for i in flagged) < 0.90
    loose = TWIST_GENE_FRAGMENT._replace(max_window_gc=0.90)
    assert not [i for i in complexity_report(sequence, loose) if i.kind == "gc_window"]


def test_summarise_separates_what_is_broken_from_what_is_merely_mentioned():
    sequence, _, _ = _planted(_random_dna(10, 37), 38)
    text = summarise(sequence)
    assert "clean against" in text, text
    assert "mention but allow" in text and "repeat_region" in text
    assert "mention" not in summarise(sequence, show_notices=False)


# --- inexact repeats at vendor scale -------------------------------------------------
#
# Calibration: Twist quoted F2_DCAF12L1_domain of the 261113 order "Complex", for two
# instances of "Direct repeat with >=68C Tm" at 510-537 and 921-945 of the 1154 bp
# fragment. The first is a real repeat of 208-230 that is only visible once indels are
# allowed -- the two copies are different WD40 blades, so they align with codon-level
# gaps. The pre-existing search missed it twice over: it slid a fixed 100 bp window, and
# it was ungapped. The second instance has no partner this module can find at any frame,
# on either strand, down to 12 bp at 90 % -- see the note in the design folder's README.

F2_REPEAT_COPY = "GCGATTGAACTGAACCCGAGCAA"
F2_REPEAT_PARTNER = "GCGATTATTAACCCGAGTAA"


def test_near_repeats_finds_a_repeat_with_indels_that_homologous_regions_cannot():
    """The 261113 miss, in miniature: same blade twice, out of register by 3 bases."""
    filler = _random_dna(300, 7)
    sequence = filler[:100] + F2_REPEAT_COPY + filler[100:250] + F2_REPEAT_PARTNER + filler[250:]
    hits = near_repeats(sequence, min_length=18, min_identity=0.75)
    assert hits, "a 78 % identical gapped repeat should be found"
    best = max(hits, key=lambda hit: hit.length)
    assert best.gaps > 0, "the two copies differ in length; the alignment must carry gaps"
    assert sequence[best.first : best.first_end].startswith("GCGATT")
    # the rule it replaces sees nothing here: the repeat is far shorter than one window
    assert homologous_regions(sequence, window=100, min_identity=0.70) == []


def test_identity_is_the_threshold_that_controls_the_chance_rate():
    """And the default is deliberately loose enough to fire on chance.

    A gapped local alignment anchored at every shared 8-mer always finds something, so the
    question is not whether the rule fires on random DNA -- it does -- but whether that
    costs anything. It does not: on the 92 fragments of the 261113 order every threshold
    down to 16 bp/0.65 converged to 92/92 clean for about 0.3 % of bases edited. Specificity
    was the first calibration and it was wrong, because 20 bp/0.80 did not reach the 23 bp,
    78 % repeat the vendor actually flagged. Length barely moves the rate; identity does.
    """
    rates = {
        min_identity: sum(
            1
            for seed in range(40)
            if near_repeats(_random_dna(1100, seed), min_identity=min_identity)
        )
        for min_identity in (0.70, 0.80)
    }
    assert rates[0.70] > rates[0.80], rates
    lengths = {
        min_length: sum(
            1
            for seed in range(40)
            if near_repeats(_random_dna(1100, seed), min_length=min_length, min_identity=0.75)
        )
        for min_length in (18, 22)
    }
    assert lengths[18] >= lengths[22], lengths


def test_a_perfect_repeat_is_reported_once_not_twice():
    """An exact repeat is the exact_repeat rule's business, not also the near_repeat one."""
    motif = "ACGTTGCATTGACCTAGGATTCAG"
    sequence = _random_dna(200, 3) + motif + _random_dna(200, 4) + motif + _random_dna(200, 5)
    kinds = [issue.kind for issue in complexity_report(sequence)]
    assert kinds.count("exact_repeat") == 1
    assert "near_repeat" not in kinds


def test_nearest_neighbour_tm_beats_the_long_duplex_formula_on_short_duplexes():
    """The ``-500/length`` term understates a short duplex, and worse the shorter it is.

    The gap is a few degrees at 28 bp and grows as the duplex shrinks, which is the range
    a vendor's repeat rule lives in. It is not the whole story for why the Tm rule never
    fired -- the mismatch penalty both models share costs an inexact repeat far more -- but
    it is the part that belongs to the formula.
    """
    motif = "GCTGGCGTGCGGCGGCAAAAACCAGGAA"
    gaps = [
        repeat_tm(motif[:n]) - duplex_tm(n, gc_fraction(motif[:n])) for n in (14, 20, 28)
    ]
    # positive throughout, but not monotonic: nearest-neighbour reads the actual stacks,
    # so how far the approximation is off depends on the sequence, not only its length
    assert all(gap > 0 for gap in gaps), gaps
    # and the two models converge once the duplex is long enough for the approximation
    long_motif = (motif * 8)[:200]
    assert repeat_tm(long_motif) == pytest.approx(
        duplex_tm(len(long_motif), gc_fraction(long_motif)), abs=6.0
    )
    assert math.isnan(nearest_neighbour_tm("A"))
    assert math.isnan(nearest_neighbour_tm("ACGTN"))


def test_an_issue_on_its_limit_still_costs_something():
    """Otherwise it is reported and unrepairable: see :data:`ISSUE_FLOOR`."""
    boundary = Issue("near_repeat", "on the line", 0, 20, 0.80, 0.80)
    assert boundary.excess == 0.0
    sequence = _random_dna(400, 11)
    assert score(sequence) == 0.0  # a clean sequence is still exactly zero
    with_issue = _random_dna(200, 12)
    with_issue = with_issue + "ACGTTGCATTGACCTAGGATTCAG" * 2 + with_issue
    assert score(with_issue) >= ISSUE_FLOOR
