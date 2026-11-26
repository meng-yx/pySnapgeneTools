"""Trimming a gene-fragment design down to what a clonal-gene order wants.

The fragment used here is the shape of a real one: a pad, the upstream site whose last three
bases are the start codon, the coding sequence, a stop, the downstream site, another pad.
Every assertion is about a case that would otherwise be discovered in the vendor's preview of
the finished plasmid, or not at all.
"""

from __future__ import annotations

import pytest
from Bio.Restriction import NdeI, XhoI

from pysnapgene.design import (
    TWIST_GENE_FRAGMENT,
    complexity_report,
    in_context,
    vendor_insert,
)

PAD_5, NDE = "AGAAGGAGATATACAT", "CATATG"  # the pad's last 3 bases are the site's first 3
CODING = "CATCATCACCACCATCAC" + "GACTCTGAAGTT" + "TAA"
XHO, PAD_3 = "CTCGAG", "CACCACCACC"
FRAGMENT = PAD_5 + "ATG" + CODING + XHO + PAD_3


def test_the_sites_and_the_pads_come_off():
    upload = vendor_insert(FRAGMENT, NdeI, XhoI)
    assert upload.insert == CODING
    assert upload.head == PAD_5 + "ATG", "the ATG belongs to the vendor's NdeI site"
    assert upload.tail == XHO + PAD_3
    assert upload.head + upload.insert + upload.tail == FRAGMENT


def test_neither_site_survives_in_the_upload():
    upload = vendor_insert(FRAGMENT, NdeI, XhoI)
    assert NDE not in upload.insert and XHO not in upload.insert


def test_a_recognition_sequence_works_as_well_as_an_enzyme():
    assert vendor_insert(FRAGMENT, NDE, XHO) == vendor_insert(FRAGMENT, NdeI, XhoI)


def test_the_frame_check_catches_a_pad_of_the_wrong_length():
    # The ATG is the vendor's, so an insert that is not whole codons shifts everything after
    # it. Two extra bases in front of the stop is the kind of slip this is for.
    broken = PAD_5 + "ATG" + CODING + "GG" + XHO + PAD_3
    assert vendor_insert(broken, NdeI, XhoI).insert.endswith("TAAGG")
    with pytest.raises(ValueError, match="whole number of codons"):
        vendor_insert(broken, NdeI, XhoI, in_frame=True)


def test_a_site_inside_the_coding_sequence_is_refused():
    # Two XhoI sites and the vendor's choice of which to cut at is not ours to guess.
    doubled = PAD_5 + "ATG" + CODING[:9] + XHO + CODING[9:] + XHO + PAD_3
    with pytest.raises(ValueError, match="occurs 2 times"):
        vendor_insert(doubled, NdeI, XhoI)


def test_a_missing_site_is_refused():
    with pytest.raises(ValueError, match="is not in the fragment"):
        vendor_insert(PAD_5 + "ATG" + CODING + PAD_3, NdeI, XhoI)


def test_the_two_sites_in_the_wrong_order_is_refused():
    with pytest.raises(ValueError, match="ends before"):
        vendor_insert(FRAGMENT, XhoI, NdeI)


def test_a_site_is_found_on_either_strand():
    # BamHI's GGATCC is palindromic, EcoRI's GAATTC is not; a design that spells the
    # downstream site on the bottom strand still has one site, and it still has to be found.
    fragment = PAD_5 + "ATG" + CODING + "GAATTC" + PAD_3
    assert vendor_insert(fragment, NdeI, "GAATTC").insert == CODING
    assert vendor_insert(fragment, NdeI, "GAATTC") == vendor_insert(fragment, NdeI, "GAATTC")
    flipped = PAD_5 + "ATG" + CODING + "TTCGAA"  # the rc of a non-palindromic site
    assert vendor_insert(flipped, NdeI, "TTCGAA").insert == CODING
    with pytest.raises(ValueError, match="occurs 2 times"):
        vendor_insert(PAD_5 + "ATG" + CODING + "GAATTC" + "GAATTC", NdeI, "GAATTC")


def test_what_the_mis_upload_would_have_cost():
    """The whole fragment, uploaded to a clonal-gene order, inside the vendor's vector."""
    from Bio.Seq import Seq

    vector_5, vector_3 = "TTTAACTTTAAGAAGGAGATATACATATG", "CTCGAGCACCACCACCACCACCACTGA"
    right = vector_5 + vendor_insert(FRAGMENT, NdeI, XhoI).insert + vector_3
    wrong = vector_5 + FRAGMENT + vector_3

    def from_the_atg(plasmid):
        orf = plasmid[plasmid.index("CATATG") + 3 :]
        return str(Seq(orf[: len(orf) // 3 * 3]).translate(to_stop=True))

    assert from_the_atg(right).startswith("MHHHHHH")
    assert not from_the_atg(wrong).startswith("MHHHHHH"), (
        "the pad shifted the vendor's ATG out of frame"
    )
    assert right.count(XHO) == 1 and wrong.count(XHO) == 2, "XhoI stops being unique"


# --------------------------------------------------------------------------- in_context

#: pET-29b(+) either side of the NdeI/XhoI window: T7 promoter, operator, RBS, CATATG ...
VECTOR_5 = (
    "GATCCCGCGAAATTAATACGACTCACTATAGGGGAATTGTGAGCGGATAACAATTCCCCTTTAACTTTAAGAAGGAGATATACATATG"
)
#: ... CTCGAG, the His tag, the stop and the T7 terminator
VECTOR_3 = "CTCGAGCACCACCACCACCACCACTGAGATCCGGCTGCTAACAAAGCCCGAAAGGAAGCTGAGTTGGCTGCTGCCACCGCTGAG"
GENE = (
    "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG"
    "CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTA"
)


def test_a_clean_insert_in_a_real_vector_is_clean():
    report = in_context(GENE, VECTOR_5, VECTOR_3)
    assert report.inside == []
    assert report.junction == []


def test_the_backbones_own_problems_are_not_the_uploads():
    """The pET-29b His tag is a 15 bp direct repeat. It is not the insert's to fix."""
    assert any(
        issue.kind == "exact_repeat" for issue in complexity_report(VECTOR_3, TWIST_GENE_FRAGMENT)
    )
    assert in_context(GENE, VECTOR_5, VECTOR_3).junction == []


def test_a_repeat_the_insert_shares_with_the_vector_is_a_junction_not_a_defect():
    padded = in_context("AGAAGGAGATATACATATG" + GENE, VECTOR_5, VECTOR_3)
    assert [issue.kind for issue in padded.junction] == ["exact_repeat"]
    assert padded.inside == []
    # and scored on its own the upload looks perfect, which is the trap
    alone = complexity_report("AGAAGGAGATATACATATG" + GENE, TWIST_GENE_FRAGMENT)
    assert not [issue for issue in alone if issue.kind == "exact_repeat"]


def test_a_repeat_wholly_inside_the_insert_is_the_uploads_own():
    motif = "ACGTTGCATTGACCTAGGAT"
    report = in_context(motif + GENE + motif, VECTOR_5, VECTOR_3)
    assert [issue.kind for issue in report.inside] == ["exact_repeat"]
    assert report.junction == []


def test_length_and_overall_gc_are_measured_on_the_upload_not_the_plasmid():
    """A 96 bp insert is under Twist's 300 bp floor however long the vector is."""
    report = in_context(GENE, VECTOR_5 * 10, VECTOR_3 * 10)
    assert [issue.kind for issue in report.whole] == ["length"]
    assert "below the 300 bp minimum" in report.whole[0].detail


def test_the_offset_maps_an_issue_back_to_the_vendors_coordinates():
    padded = in_context("AGAAGGAGATATACATATG" + GENE, VECTOR_5, VECTOR_3)
    issue = padded.junction[0]
    assert padded.offset == len(VECTOR_5)
    # the second copy is the first 19 bases of the upload
    assert issue.partner == padded.offset
    assert padded.sequence[issue.start : issue.end] == "AGAAGGAGATATACATATG"


def test_issues_collects_all_three_buckets():
    report = in_context("AGAAGGAGATATACATATG" + GENE, VECTOR_5, VECTOR_3)
    assert len(report.issues) == len(report.inside) + len(report.junction) + len(report.whole)
    assert {issue.kind for issue in report.issues} >= {"exact_repeat", "length"}


def test_what_the_vendor_actually_reported_for_261103():
    """The four "Repeat region detected" instances were two junctions, not four repeats.

    Twist's report on the 1133 bp mis-upload listed repeat regions at 25-43, 44-62,
    1161-1176 and 1177-1192: one 19 bp and one 16 bp exact direct repeat, each listed
    once per copy, each with one copy in the upload and one in the backbone. Both are
    reproduced here in miniature, and both are junctions.
    """
    pad_5, pad_3 = "AGAAGGAGATATACATATG", "CTCGAGCACCACCACC"
    report = in_context(pad_5 + GENE + pad_3, VECTOR_5, VECTOR_3)
    assert report.inside == []
    lengths = sorted(issue.end - issue.start for issue in report.junction)
    assert lengths == [16, 19]
    # trimming to what a clonal-gene order wants removes both
    trimmed = vendor_insert(VECTOR_5[-19:] + GENE + pad_3, NdeI, XhoI)
    assert in_context(trimmed.insert, VECTOR_5, VECTOR_3).junction == []
