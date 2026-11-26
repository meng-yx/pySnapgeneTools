"""House conventions for annotating a designed map, as code rather than as a habit.

A generated map and a map a person has tidied up differ in small, repeatable ways, and the
same two corrections kept coming back by hand:

*A stop codon is not a feature.* Writing one changes nothing about the construct and costs
a row in SnapGene's feature list, a colour and a line in every table built off the map. The
codon belongs to the last thing translated -- for a tagged construct, the tag -- so the
coding feature is extended over it and the separate label goes.

*A residue that differs from the reference gets labelled where it is.* A construct built
from a supplied sequence that is not quite the database entry -- a removed cysteine, a
cloning scar, a point mutant -- carries that difference for the rest of its life. Written
only in the notebook it is lost the moment someone opens the map on its own, so each
differing residue gets a box over its codon, labelled the way a mutation is normally
written: ``C285S``.

Neither is enforced on read or write: a map that came from SnapGene is left exactly as
SnapGene had it. These are for maps *this* package builds.

    >>> record = read_snapgene("P0082.dna")                      # doctest: +SKIP
    >>> absorb_stop(record)                                      # doctest: +SKIP
    StopAbsorbed(extended=['TwinStrep'], dropped=['stop'])
    >>> record.features += mutation_features(                    # doctest: +SKIP
    ...     record, native, supplied, cds=(4007, 4556), first=283)
"""

from __future__ import annotations

from collections.abc import Container, Iterable, Sequence
from typing import NamedTuple

from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from .writer.constants import Q_COLOR

__all__ = [
    "STOP_CODONS",
    "MUTATION_COLOR",
    "Mutation",
    "StopAbsorbed",
    "mutations",
    "mutation_features",
    "absorb_stop",
]

STOP_CODONS = ("TAA", "TAG", "TGA")

#: SnapGene's yellow. A mutation box is meant to be the thing you notice on the map.
MUTATION_COLOR = "#ffff00"


class Mutation(NamedTuple):
    """One residue that differs from the reference, numbered in the reference's own scheme."""

    position: int
    reference: str
    observed: str

    @property
    def label(self) -> str:
        return f"{self.reference}{self.position}{self.observed}"

    def __str__(self) -> str:
        return self.label


class StopAbsorbed(NamedTuple):
    """What :func:`absorb_stop` changed: labels extended, and labels removed."""

    extended: list[str]
    dropped: list[str]


def mutations(reference: str, observed: str, *, first: int = 1) -> list[Mutation]:
    """Every position where ``observed`` differs from ``reference``, numbered from ``first``.

    Both are proteins of the same length -- this compares residue to residue and does not
    align, because the case it is for is a supplied sequence that is meant to *be* a span of
    the reference. A length mismatch is a different problem and raises rather than guessing
    where the insertion went.
    """
    reference, observed = reference.upper(), observed.upper()
    if len(reference) != len(observed):
        raise ValueError(
            f"{len(observed)} residues supplied against {len(reference)} in the reference; "
            f"align them first, or compare the span that is meant to correspond"
        )
    return [
        Mutation(first + index, want, got)
        for index, (want, got) in enumerate(zip(reference, observed))
        if want != got
    ]


def mutation_features(
    record: SeqRecord,
    reference: str,
    observed: str,
    *,
    cds: tuple[int, int],
    first: int = 1,
    cds_strand: int = 1,
    skip: Container[int] = (),
    color: str = MUTATION_COLOR,
    feature_type: str = "misc_feature",
) -> list[SeqFeature]:
    """A box over the codon of every residue that differs from ``reference``.

    ``cds`` is the half-open span, in ``record``'s coordinates, of the coding feature that
    holds ``observed``; ``first`` is the reference number of its first residue, so TRIM21
    283-465 is ``first=283``. ``skip`` drops positions by reference number, for a difference
    that has been looked at and deliberately not annotated -- an N-terminal cloning scar,
    say. Passing one is a decision, so record why where you pass it.

    Each box is drawn without a strand, because a point annotation has no direction, and
    every codon is translated out of ``record`` and checked against the residue it is
    supposed to be: an off-by-one in ``cds`` or ``first`` is otherwise invisible on the map
    and permanent in the file.
    """
    sequence = str(record.seq).upper()
    start, end = cds
    if not 0 <= start < end <= len(sequence):
        raise ValueError(f"cds span {cds} is not inside a {len(sequence)} bp sequence")
    if (end - start) < 3 * len(observed):
        raise ValueError(
            f"cds span {cds} is {end - start} bp, too short for {len(observed)} residues"
        )

    out: list[SeqFeature] = []
    for change in mutations(reference, observed, first=first):
        if change.position in skip:
            continue
        index = change.position - first
        if cds_strand == -1:
            codon_end = end - 3 * index
            codon_start = codon_end - 3
            codon = str(Seq(sequence[codon_start:codon_end]).reverse_complement())
        else:
            codon_start = start + 3 * index
            codon_end = codon_start + 3
            codon = sequence[codon_start:codon_end]
        translated = str(Seq(codon).translate())
        if translated != change.observed:
            raise ValueError(
                f"{change.label}: the codon at {codon_start + 1}-{codon_end} is {codon}, "
                f"which is {translated}, not {change.observed} -- check cds= and first="
            )
        out.append(
            SeqFeature(
                SimpleLocation(codon_start, codon_end, None),
                type=feature_type,
                qualifiers={"label": [change.label], Q_COLOR: [color]},
            )
        )
    return out


def _codon_of(sequence: str, start: int, end: int, strand: int | None) -> str:
    """The three bases of a span, read in the direction the feature points."""
    if end - start != 3 or start < 0 or end > len(sequence):
        return ""
    piece = sequence[start:end]
    return str(Seq(piece).reverse_complement()) if strand == -1 else piece


def _label_of(feature: SeqFeature) -> str:
    return str(feature.qualifiers.get("label", [""])[0])


def absorb_stop(
    record: SeqRecord, *, types: Iterable[str] = ("CDS",), labels: Sequence[str] = ()
) -> StopAbsorbed:
    """Fold a separately annotated stop codon into the coding feature in front of it.

    What triggers it is a feature that *is* a stop codon -- three bases, reading as TAA, TAG
    or TGA along its own strand -- which is the row the convention exists to delete. The
    coding feature ending exactly where that stop begins, on the same strand and in the same
    frame, grows over it, and the stop's own feature goes. ``record`` is edited in place and
    what changed comes back, so a notebook can print it and a test can assert on it.

    Nothing happens without such a feature, and that is the point. A map read from SnapGene
    is full of coding features that happen to be followed by three bases reading TGA --
    pET-28's own C-terminal His tag, sitting downstream of the insert's stop, is one -- and
    extending those would rewrite an inherited annotation to disagree with every other copy
    of that vector. ``labels`` is the way to ask for it anyway: a feature named there is
    extended over a following stop codon whether or not anyone annotated it.

    Running it twice changes nothing the second time: the first pass leaves the coding
    feature ending *on* a stop codon, which is the condition for being left alone.

    A feature that crosses the origin is skipped. Extending one means deciding which of its
    two spans grows, and a construct whose stop codon straddles base 1 wants a person
    looking at it rather than a convention applied to it.
    """
    sequence = str(record.seq).upper()
    length = len(sequence)
    wanted = set(types)
    named = set(labels)
    simple = [f for f in record.features if len(f.location.parts) == 1]

    #: stop codons someone annotated: (start, end, strand) -> the feature to delete
    standalone: dict[tuple[int, int, int | None], SeqFeature] = {}
    for feature in simple:
        start, end = int(feature.location.start), int(feature.location.end)
        strand = feature.location.strand
        if feature.type not in wanted and _codon_of(sequence, start, end, strand) in STOP_CODONS:
            standalone[(start, end, strand)] = feature

    extended: list[str] = []
    absorbed: set[int] = set()
    for feature in simple:
        if feature.type not in wanted:
            continue
        start, end = int(feature.location.start), int(feature.location.end)
        strand = feature.location.strand
        if (end - start) % 3:
            continue
        reverse = strand == -1
        own_last = (
            _codon_of(sequence, start, start + 3, strand)
            if reverse
            else _codon_of(sequence, end - 3, end, strand)
        )
        if own_last in STOP_CODONS:
            continue  # already absorbed
        stop_span = (start - 3, start) if reverse else (end, end + 3)
        if not 0 <= stop_span[0] < stop_span[1] <= length:
            continue
        if _codon_of(sequence, stop_span[0], stop_span[1], strand) not in STOP_CODONS:
            continue
        annotated = standalone.get((*stop_span, strand)) or standalone.get((*stop_span, None))
        if annotated is None and _label_of(feature) not in named:
            continue  # nobody annotated this stop, and nobody asked for it to be absorbed
        new_span = (start - 3, end) if reverse else (start, end + 3)
        feature.location = SimpleLocation(new_span[0], new_span[1], strand)
        extended.append(_label_of(feature))
        if annotated is not None:
            absorbed.add(id(annotated))

    dropped = [_label_of(f) for f in record.features if id(f) in absorbed]
    record.features = [f for f in record.features if id(f) not in absorbed]
    return StopAbsorbed(extended, dropped)
