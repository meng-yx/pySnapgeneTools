"""Protein to DNA: the deterministic builder.

What has to hold for the output to be orderable: the protein is untouched, frozen parts
are untouched, forbidden motifs are absent from what was encoded, two copies of one element
are spelled differently, and the same inputs give the same sequence every time.
"""

from __future__ import annotations

import random

import pytest
from Bio.Seq import Seq

from pysnapgene.design import (
    TWIST_DEREPEAT,
    TWIST_GENE_FRAGMENT,
    TWIST_QUIET,
    CodonUsage,
    build_dna,
    complexity_report,
    exact_repeats,
    fix_complexity,
    frozen,
    gc_fraction,
    identity,
    identity_floor,
    near_repeats,
    notices,
    protein,
    repeat_density,
    score,
    translate,
)

# Real E. coli-ish usage for the amino acids the test proteins use, with enough synonyms
# to leave the builder a choice.
USAGE = CodonUsage(
    {
        "GGT": ("G", 0.34),
        "GGC": ("G", 0.40),
        "GGA": ("G", 0.11),
        "GGG": ("G", 0.15),
        "AGT": ("S", 0.15),
        "AGC": ("S", 0.28),
        "TCT": ("S", 0.15),
        "TCC": ("S", 0.15),
        "TCA": ("S", 0.12),
        "TCG": ("S", 0.15),
        "GAT": ("D", 0.63),
        "GAC": ("D", 0.37),
        "AAA": ("K", 0.74),
        "AAG": ("K", 0.26),
        "CTG": ("L", 0.50),
        "CTT": ("L", 0.10),
        "CTC": ("L", 0.10),
        "CTA": ("L", 0.04),
        "TTA": ("L", 0.13),
        "TTG": ("L", 0.13),
        "GAA": ("E", 0.68),
        "GAG": ("E", 0.32),
        "GTG": ("V", 0.37),
        "GTT": ("V", 0.26),
        "GTC": ("V", 0.22),
        "GTA": ("V", 0.15),
        "ACC": ("T", 0.44),
        "ACT": ("T", 0.17),
        "ACA": ("T", 0.13),
        "ACG": ("T", 0.27),
        "ATG": ("M", 1.00),
        "TGG": ("W", 1.00),
        "CAT": ("H", 0.57),
        "CAC": ("H", 0.43),
        "CCG": ("P", 0.52),
        "CCA": ("P", 0.19),
        "CCT": ("P", 0.16),
        "CCC": ("P", 0.12),
        "TTT": ("F", 0.57),
        "TTC": ("F", 0.43),
        "CGT": ("R", 0.38),
        "CGC": ("R", 0.40),
        "CGG": ("R", 0.10),
        "CGA": ("R", 0.06),
        "AAT": ("N", 0.45),
        "AAC": ("N", 0.55),
        "CAA": ("Q", 0.35),
        "CAG": ("Q", 0.65),
        "ATT": ("I", 0.51),
        "ATC": ("I", 0.42),
        "ATA": ("I", 0.07),
        "GCG": ("A", 0.36),
        "GCC": ("A", 0.27),
        "GCA": ("A", 0.21),
        "GCT": ("A", 0.16),
        "TAT": ("Y", 0.57),
        "TAC": ("Y", 0.43),
        "TGT": ("C", 0.45),
        "TGC": ("C", 0.55),
    }
)

PEPTIDE = (
    "MKSTVLGDWEQTAAYNLDQVLEQGGVSSLLQNLAVSVTPIQRIVRSGENALKIDIHVIIPYEGLSADQMAQIEEVFK"
    "VVYPVDDHHFKVILPYGTLVIDGVTPNMLNYFGRPYEGIAVFDGKKITVTGTLWNGNKIIDERLITPDGSMLFRVTIN"
)
SHORT = "MKSTVLGDWEQTAAYNLDQ"


def _random_dna(length: int, seed: int) -> str:
    return "".join(random.Random(seed).choices("ATGC", k=length))


def test_the_protein_is_what_was_asked_for():
    design = build_dna([protein("p", PEPTIDE)], USAGE)
    assert translate(design.sequence) == PEPTIDE


def test_the_same_inputs_give_the_same_sequence():
    plan = [protein("a", PEPTIDE), frozen("mid", "ATGCATGC"), protein("b", PEPTIDE, unlike=["a"])]
    first = build_dna(plan, USAGE)
    second = build_dna(plan, USAGE)
    assert first.sequence == second.sequence
    # and no hidden global state: a different random stream must not matter
    random.seed(1234)
    assert build_dna(plan, USAGE).sequence == first.sequence


def test_frozen_parts_are_kept_verbatim():
    cassette = _random_dna(90, 1)
    design = build_dna(
        [protein("head", SHORT), frozen("cassette", cassette), protein("tail", SHORT)],
        USAGE,
    )
    assert design.part("cassette") == cassette
    assert cassette in design.sequence


def test_a_frozen_part_may_contain_a_forbidden_motif():
    """A ccdB cassette carries its own BsaI sites; the parts beside it still get encoded."""
    cassette = "AAAA" + "GGTCTC" + _random_dna(60, 2) + "GAGACC" + "AAAA"
    design = build_dna(
        [protein("head", SHORT), frozen("cassette", cassette), protein("tail", SHORT)],
        USAGE,
        forbidden=["GGTCTC"],
    )
    assert design.part("cassette") == cassette
    assert design.sequence.count("GGTCTC") == 1, "no new site was created"
    assert design.sequence.count("GAGACC") == 1


def test_forbidden_motifs_are_kept_out_of_encoded_parts():
    design = build_dna([protein("p", PEPTIDE * 2)], USAGE, forbidden=["GGTCTC", "GAATTC"])
    for motif in ("GGTCTC", "GAATTC"):
        assert motif not in design.sequence
        assert str(Seq(motif).reverse_complement()) not in design.sequence


def test_unlike_makes_the_second_copy_different():
    plain = build_dna([protein("a", PEPTIDE), protein("b", PEPTIDE)], USAGE)
    apart = build_dna([protein("a", PEPTIDE), protein("b", PEPTIDE, unlike=["a"])], USAGE)
    same = identity(plain.part("a"), plain.part("b"))
    different = identity(apart.part("a"), apart.part("b"))
    # Even without unlike the encoder avoids repeating what it has already written, and
    # since the near-repeat rule reaches the scale these copies differ at, the repair pass
    # now drives them apart too -- so plain lands well short of verbatim on its own.
    # ``unlike`` is still what reaches the floor, in one pass instead of dozens of edits.
    assert 0.70 < same < 0.85
    assert different == pytest.approx(identity_floor(PEPTIDE, USAGE), abs=0.01)
    assert different < same - 0.10
    assert translate(apart.part("b")) == PEPTIDE


def test_unlike_lowers_the_repeat_density_too():
    plain = build_dna([protein("a", PEPTIDE), protein("b", PEPTIDE)], USAGE, repair=False)
    apart = build_dna(
        [protein("a", PEPTIDE), protein("b", PEPTIDE, unlike=["a"])], USAGE, repair=False
    )
    assert repeat_density(apart.sequence) < repeat_density(plain.sequence)
    assert max((p.length for p in exact_repeats(apart.sequence, 9)), default=0) < 20


def test_unlike_must_name_an_earlier_part():
    with pytest.raises(ValueError, match="not built before it"):
        build_dna([protein("b", SHORT, unlike=["a"]), protein("a", SHORT)], USAGE)


def test_duplicate_names_are_refused():
    with pytest.raises(ValueError, match="share a name"):
        build_dna([protein("a", SHORT), protein("a", SHORT)], USAGE)


def test_an_editable_dna_part_must_be_in_frame():
    with pytest.raises(ValueError, match="whole number of codons"):
        frozen("x", "ATGCA", editable=True)
    assert frozen("x", "ATGCA").dna == "ATGCA", "a frozen part needs no frame"


def test_an_empty_or_broken_protein_is_refused():
    with pytest.raises(ValueError, match="empty"):
        protein("x", "")
    with pytest.raises(ValueError, match="internal stop"):
        protein("x", "MK*MK")


def test_spans_locate_every_part():
    design = build_dna(
        [protein("a", SHORT), frozen("mid", "ATGCATGCAT"), protein("b", SHORT)], USAGE
    )
    for name, (start, end) in design.spans.items():
        assert design.sequence[start:end] == design.part(name)
    assert design.spans["a"][1] == design.spans["mid"][0]
    assert design.spans["mid"][1] == design.spans["b"][0]


def test_repair_lowers_the_score_without_changing_the_protein():
    repetitive = build_dna([protein("p", PEPTIDE), protein("q", PEPTIDE)], USAGE, repair=False)
    before = score(repetitive.sequence)
    assert before > 0
    fixed = fix_complexity(repetitive.sequence, [(0, len(repetitive.sequence))], USAGE)
    assert score(fixed.sequence) < before
    assert translate(fixed.sequence) == translate(repetitive.sequence)
    assert fixed.edits > 0


def test_repair_leaves_everything_outside_the_editable_spans_alone():
    cassette = _random_dna(99, 3)
    start = build_dna(
        [protein("p", PEPTIDE), frozen("c", cassette), protein("q", PEPTIDE)], USAGE, repair=False
    )
    at = start.spans["c"]
    editable = [(0, at[0]), (at[1], len(start.sequence))]
    fixed = fix_complexity(start.sequence, editable, USAGE)
    assert fixed.sequence[at[0] : at[1]] == cassette


def test_an_unfixable_issue_is_reported_not_raised():
    """Two identical frozen copies cannot be repaired; the report says so."""
    block = _random_dna(120, 4)
    sequence = block + _random_dna(300, 5) + block
    fixed = fix_complexity(sequence, [], USAGE)  # nothing editable at all
    assert fixed.sequence == sequence
    assert fixed.edits == 0
    assert any(issue.kind == "exact_repeat" for issue in fixed.issues)
    assert not fixed.clean


def test_a_tandem_duplication_is_improved_but_not_made_clean():
    """The hardest case there is, and it does not come back clean -- which is the point.

    A verbatim tandem duplication of one peptide cannot be spelled into two dissimilar
    halves: :func:`identity_floor` is around 0.62 and the whole-region rule wants 0.70 over
    its best 100 bp window, which no codon choice reaches for two copies of one sequence.
    The repair gets the halves from 0.88 down to about 0.76 and then reports what is left.

    This test used to assert ``design.clean``, and that passed for a bad reason:
    :func:`homologous_regions` only examines an offset that carries a shared 9-mer, so two
    edits that broke the last shared 9-mer made a 465 bp, 87 %-identical duplication
    *invisible* rather than absent. Driving the real identity down keeps enough seeds alive
    for the region to stay reported. A build that admits the duplication is worth more than
    one that is quietly blind to it, so the honest outcome is what is pinned here.
    """
    design = build_dna([protein("p", PEPTIDE * 2)], USAGE)
    half = len(design.sequence) // 2
    assert not design.clean
    kinds = {issue.kind for issue in design.issues}
    assert "homology" in kinds, kinds
    # and the short-scale rule agrees with the long-scale one here, as it should: a verbatim
    # duplication is a repeat at every scale you care to measure it at
    assert kinds <= {"homology", "near_repeat", "repeat_tm"}, kinds
    assert identity(design.sequence[:half], design.sequence[half:]) < 0.80
    # and it is genuinely better than leaving the repair to the whole-region rule alone
    blind = build_dna([protein("p", PEPTIDE * 2)], USAGE, ignore=("near_repeat", "repeat_tm"))
    assert identity(design.sequence[:half], design.sequence[half:]) < identity(
        blind.sequence[:half], blind.sequence[half:]
    )


def test_report_mentions_what_is_left():
    design = build_dna([protein("p", SHORT)], USAGE)  # 57 bp: under the length floor
    assert "length" in design.report()
    assert not design.clean


def test_ignore_passes_through_to_the_rules():
    design = build_dna([protein("p", SHORT)], USAGE, ignore=["length"])
    assert design.clean


def test_rules_are_honoured():
    strict = TWIST_GENE_FRAGMENT._replace(max_repeat_density=0.0, min_length=0)
    design = build_dna([protein("p", PEPTIDE)], USAGE, rules=strict, rounds=50)
    assert repeat_density(design.sequence) <= repeat_density(
        build_dna([protein("p", PEPTIDE)], USAGE, rules=strict, repair=False).sequence
    )


def test_identity_measures_what_exact_repeats_cannot():
    a = _random_dna(300, 6)
    b = "".join(base if i % 10 else "A" for i, base in enumerate(a))
    assert 0.85 < identity(a, b) < 1.0
    assert identity(a, a) == 1.0
    assert identity("", "x") == 0.0


def test_a_real_design_clears_the_vendor_rules():
    """The shape that was quoted as complex: two copies of one protein round a cassette."""
    cassette = _random_dna(469, 7)
    design = build_dna(
        [
            frozen("arm", "AATTGGTCTCAAGGA"),
            protein("copy_a", PEPTIDE),
            frozen("ccdB", cassette),
            protein("copy_b", PEPTIDE, unlike=["copy_a"]),
        ],
        USAGE,
        forbidden=["GGTCTC"],
    )
    assert design.clean, design.report()
    assert identity(design.part("copy_a"), design.part("copy_b")) < 0.70
    assert complexity_report(design.sequence) == []


def test_identity_floor_is_a_floor():
    floor = identity_floor(PEPTIDE, USAGE)
    design = build_dna([protein("a", PEPTIDE), protein("b", PEPTIDE, unlike=["a"])], USAGE)
    measured = identity(design.part("a"), design.part("b"))
    assert 0.5 < floor < 0.75
    assert measured >= floor - 1e-9, "no spelling can beat the floor"
    assert measured < floor + 0.10, "unlike should land close to it"


def test_identity_floor_is_one_for_a_protein_with_no_choice():
    assert identity_floor("MW", USAGE) == 1.0
    assert identity_floor("", USAGE) == 0.0


def test_a_gs_linker_is_gc_rich_enough_to_break_the_window_limit():
    """The real case: a Twin-Strep's GS linker, which a vendor flags at 50 bp resolution.

    Glycine and serine are spelled GGC and AGC by frequency, and a run of them reaches
    80 % GC on its own. Frozen -- a spelling reused from an earlier plasmid -- there is
    nothing the repair can do and the report says so; editable, a couple of codons fix it.
    """
    linker = "WSHPQFEK" + "GGGSGGGSGGSA" * 3 + "WSHPQFEK"
    verbatim = build_dna([protein("pad", PEPTIDE), protein("tag", linker)], USAGE, repair=False)
    hot = verbatim.part("tag")
    assert gc_fraction(hot) > 0.70, "the default spelling of a GS linker really is this GC-rich"

    stuck = build_dna([protein("pad", PEPTIDE), frozen("tag", hot)], USAGE)
    assert any(i.kind == "gc_window" for i in stuck.issues)
    assert stuck.part("tag") == hot, "a frozen part is not re-spelled to fix a window"

    fixed = build_dna([protein("pad", PEPTIDE), frozen("tag", hot, editable=True)], USAGE)
    assert not any(i.kind == "gc_window" for i in fixed.issues)
    assert translate(fixed.part("tag")) == linker
    # 0.20, not 0.15: a GS linker is a tandem repeat as well as a GC island, so since the
    # inexact-repeat rule exists the repair is paying for both out of the same codons. It
    # cannot win the repeat one -- GGGSGGGSGGSA thrice has no spelling that is not a repeat
    # of itself -- which is exactly the "report it, do not pretend" case.
    assert fixed.edits <= 0.20 * len(hot), "a GC window costs codons, not a re-encode"


def test_quiet_rules_cost_edits_and_remove_the_notices():
    plan = [protein("a", PEPTIDE), protein("b", PEPTIDE, unlike=["a"])]
    default = build_dna(plan, USAGE)
    quiet = build_dna(plan, USAGE, rules=TWIST_QUIET)
    assert notices(quiet.sequence, TWIST_QUIET) == []
    assert len(notices(quiet.sequence)) < len(notices(default.sequence))
    assert quiet.edits > default.edits, "a silent report is paid for in codons"
    assert translate(quiet.sequence) == translate(default.sequence)


def test_a_repeat_architecture_protein_can_be_built_clean():
    """The case the 261113 order turned on, and the reason the repeat rule can be loose.

    A WD40/ankyrin/LRR/TPR protein is a stack of near-identical blades, so a deterministic
    codon chooser turns weak protein similarity into strong DNA similarity: in the real case
    two blades only 4/10 identical in peptide came out 79 % identical in DNA. The rule has to
    be loose enough to see that, which means loose enough to fire on chance too -- which is
    only affordable if the repair pass converges anyway. It does, and this pins that.
    """
    rng = random.Random(11)
    blade = "GSVKTLEGHTGPVNALAFSPDGKYLASGSDDKTIRLWDV"
    blades = []
    for _ in range(6):
        mutable = list(blade)
        # ~20 of 39 positions, which lands the blades near 50 % identical to each other --
        # a real WD40 propeller is nearer 20-30 %, and at 8 substitutions (80 % identity)
        # the DNA identity floor puts "clean at 18 bp/70 %" out of reach for any spelling
        for _ in range(20):
            mutable[rng.randrange(len(mutable))] = rng.choice("ACDEFGHIKLMNPQRSTVWY")
        blades.append("".join(mutable))
    peptide = "".join(blades)

    # against the defensive preset, which is the one that reaches a 78 %-identical repeat
    design = build_dna([protein("propeller", peptide)], USAGE, rules=TWIST_DEREPEAT)
    assert translate(design.part("propeller")) == peptide
    assert design.clean, design.report()
    # and the repair stays affordable. These blades are 31/39 identical to each other,
    # which is far more repetitive than a real propeller -- the 92 real fragments of the
    # 261113 order came clean against this same preset for 121 edits in 39,541 bp, 0.3 %.
    assert design.edits < 0.10 * len(design.sequence), design.report()
    # the looser preset is strictly stronger: nothing it would flag survives it
    assert near_repeats(
        design.sequence,
        min_length=TWIST_DEREPEAT.min_repeat_length,
        min_identity=TWIST_DEREPEAT.max_near_identity,
    ) == []
