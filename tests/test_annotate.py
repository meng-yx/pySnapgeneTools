"""The map conventions: a stop codon belongs to the tag, a difference gets a box.

Both are corrections that were being made by hand on generated maps, so the tests are
written the way the hand edit was: did the right feature grow, did the right row go, and is
the box over the codon that actually spells the substituted residue.
"""

from __future__ import annotations

from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from pysnapgene import (
    MUTATION_COLOR,
    Q_COLOR,
    absorb_stop,
    mutation_features,
    mutations,
    read_snapgene,
    write_snapgene,
)

# ATG + 8 codons, then TAA, then a short tail. The CDS below stops one codon short of it,
# which is exactly what a parts list produces when the stop is its own part.
TAG_AA = "MWSHPQFEK"
CODING = "ATGTGGAGCCATCCGCAGTTTGAAAAA"
PLASMID = "CCCGGGAAATTT" + CODING + "TAA" + "GCGGCCGCTTAATTAAGGG"
AT = len("CCCGGGAAATTT")


def _record(sequence: str, features: list[SeqFeature]) -> SeqRecord:
    record = SeqRecord(Seq(sequence), id="pConv", name="pConv", description="conventions")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "circular"
    record.features = features
    return record


def _cds(start: int, end: int, label: str, strand: int = 1) -> SeqFeature:
    return SeqFeature(
        SimpleLocation(start, end, strand),
        type="CDS",
        qualifiers={"label": [label], Q_COLOR: ["#c7b0e3"]},
    )


def _stop_label(start: int) -> SeqFeature:
    return SeqFeature(
        SimpleLocation(start, start + 3, 1),
        type="misc_feature",
        qualifiers={"label": ["stop"], Q_COLOR: ["#ffef86"]},
    )


def test_a_trailing_stop_is_folded_into_the_last_coding_feature():
    end = AT + len(CODING)
    record = _record(PLASMID, [_cds(AT, end, "tag"), _stop_label(end)])
    changed = absorb_stop(record)
    assert changed.extended == ["tag"] and changed.dropped == ["stop"]
    assert len(record.features) == 1
    grown = record.features[0]
    assert (int(grown.location.start), int(grown.location.end)) == (AT, end + 3)
    assert grown.qualifiers[Q_COLOR] == ["#c7b0e3"], "the feature keeps everything else"
    coding = str(record.seq)[AT : end + 3]
    assert str(Seq(coding).translate()) == TAG_AA + "*"


def test_absorbing_a_stop_twice_changes_nothing_the_second_time():
    end = AT + len(CODING)
    record = _record(PLASMID, [_cds(AT, end, "tag"), _stop_label(end)])
    absorb_stop(record)
    spans = [(int(f.location.start), int(f.location.end)) for f in record.features]
    again = absorb_stop(record)
    assert again == ([], [])
    assert [(int(f.location.start), int(f.location.end)) for f in record.features] == spans


def test_a_feature_that_already_includes_its_stop_is_left_alone(record):
    """The conftest plasmid's two ORFs both end on their own stop."""
    before = [(int(f.location.start), int(f.location.end)) for f in record.features]
    assert absorb_stop(record) == ([], [])
    assert [(int(f.location.start), int(f.location.end)) for f in record.features] == before


def test_a_reverse_strand_stop_is_absorbed_at_the_other_end():
    reverse = str(Seq(PLASMID).reverse_complement())
    # the same construct read the other way: the stop now sits before the CDS
    end = len(reverse) - AT
    start = end - len(CODING)
    stop = SeqFeature(
        SimpleLocation(start - 3, start, -1),
        type="misc_feature",
        qualifiers={"label": ["stop"]},
    )
    record = _record(reverse, [_cds(start, end, "tag", strand=-1), stop])
    assert absorb_stop(record).extended == ["tag"]
    grown = record.features[0]
    assert (int(grown.location.start), int(grown.location.end)) == (start - 3, end)
    coding = Seq(reverse[start - 3 : end]).reverse_complement()
    assert str(coding.translate()) == TAG_AA + "*"


def test_only_a_feature_that_is_exactly_the_stop_is_dropped():
    end = AT + len(CODING)
    overlapping = SeqFeature(
        SimpleLocation(end - 6, end + 9, 1),
        type="misc_feature",
        qualifiers={"label": ["3' UTR-ish"]},
    )
    record = _record(PLASMID, [_cds(AT, end, "tag"), _stop_label(end), overlapping])
    changed = absorb_stop(record)
    assert changed == (["tag"], ["stop"])
    assert [f.qualifiers["label"][0] for f in record.features] == ["tag", "3' UTR-ish"], (
        "a feature merely overlapping the stop is not a stop label"
    )


def test_an_unannotated_stop_is_left_alone():
    """The inherited-annotation case: pET-28's own His tag is followed by TGA.

    Extending that would make this map's 6xHis disagree with every other copy of the
    vector, so a stop nobody annotated is not absorbed unless it is asked for by name.
    """
    end = AT + len(CODING)
    record = _record(PLASMID, [_cds(AT, end, "inherited_tag")])
    assert absorb_stop(record) == ([], [])
    assert (int(record.features[0].location.end)) == end


def test_labels_asks_for_an_unannotated_stop_by_name():
    end = AT + len(CODING)
    record = _record(PLASMID, [_cds(AT, end, "tag")])
    assert absorb_stop(record, labels=["something else"]) == ([], [])
    assert absorb_stop(record, labels=["tag"]) == (["tag"], [])
    assert int(record.features[0].location.end) == end + 3


def test_mutations_are_numbered_in_the_reference_scheme():
    native = "RTCAVHITL"
    supplied = "GTSAVHITL"
    found = mutations(native, supplied, first=283)
    assert [m.label for m in found] == ["R283G", "C285S"]
    assert found[1] == (285, "C", "S")
    assert str(found[1]) == "C285S"
    assert mutations(native, native, first=283) == []


def test_mutations_refuse_a_length_mismatch():
    try:
        mutations("RTCA", "RTC", first=1)
    except ValueError as error:
        assert "align them first" in str(error)
    else:
        raise AssertionError("a length mismatch must not be guessed at")


def test_a_mutation_gets_a_box_over_its_own_codon():
    record = _record(PLASMID, [_cds(AT, AT + len(CODING), "tag")])
    # the construct spells MWSHPQFEK; pretend the reference has a cysteine at residue 3
    reference = "MWCHPQFEK"
    boxes = mutation_features(record, reference, TAG_AA, cds=(AT, AT + len(CODING)), first=1)
    assert len(boxes) == 1
    box = boxes[0]
    assert box.qualifiers["label"] == ["C3S"]
    assert box.qualifiers[Q_COLOR] == [MUTATION_COLOR]
    assert box.location.strand is None, "a point annotation has no direction"
    start, end = int(box.location.start), int(box.location.end)
    assert (start, end) == (AT + 6, AT + 9)
    assert str(Seq(str(record.seq)[start:end]).translate()) == "S"


def test_a_mutation_box_on_a_reverse_strand_cds():
    reverse = str(Seq(PLASMID).reverse_complement())
    end = len(reverse) - AT
    start = end - len(CODING)
    record = _record(reverse, [_cds(start, end, "tag", strand=-1)])
    boxes = mutation_features(record, "MWCHPQFEK", TAG_AA, cds=(start, end), first=1, cds_strand=-1)
    assert [b.qualifiers["label"][0] for b in boxes] == ["C3S"]
    at = boxes[0].location
    codon = Seq(reverse[int(at.start) : int(at.end)]).reverse_complement()
    assert str(codon.translate()) == "S"


def test_an_off_by_one_in_the_span_is_refused_rather_than_drawn():
    record = _record(PLASMID, [_cds(AT, AT + len(CODING), "tag")])
    try:
        # the span shifted by a codon: still long enough, still in frame, still wrong
        mutation_features(record, "MWCHPQFEK", TAG_AA, cds=(AT + 3, AT + len(CODING) + 3), first=1)
    except ValueError as error:
        assert "check cds=" in str(error)
    else:
        raise AssertionError("a box over the wrong codon is permanent and invisible")


def test_a_difference_can_be_declared_and_left_unlabelled():
    record = _record(PLASMID, [_cds(AT, AT + len(CODING), "tag")])
    boxes = mutation_features(
        record,
        "RWCHPQFEK",  # differs at residue 1 as well
        TAG_AA,
        cds=(AT, AT + len(CODING)),
        first=1,
        skip={1},  # an N-terminal scar, looked at and deliberately not annotated
    )
    assert [b.qualifiers["label"][0] for b in boxes] == ["C3S"]


def test_both_conventions_survive_a_write_and_a_read(tmp_path):
    end = AT + len(CODING)
    record = _record(PLASMID, [_cds(AT, end, "tag"), _stop_label(end)])
    absorb_stop(record)
    record.features += mutation_features(record, "MWCHPQFEK", TAG_AA, cds=(AT, end), first=1)
    path = tmp_path / "conventions.dna"
    write_snapgene(record, path)
    back = read_snapgene(path)
    assert str(back.seq) == PLASMID
    spans = {
        str(f.qualifiers.get("label", [""])[0]): (int(f.location.start), int(f.location.end))
        for f in back.features
    }
    assert spans == {"tag": (AT, end + 3), "C3S": (AT + 6, AT + 9)}
    box = next(f for f in back.features if f.qualifiers["label"] == ["C3S"])
    assert box.location.strand is None
    assert box.qualifiers[Q_COLOR] == [MUTATION_COLOR]
