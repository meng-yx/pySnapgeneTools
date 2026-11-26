# `pysnapgene.annotate` — the map conventions

A map this package generates and a map a person has tidied up differ in small, repeatable ways.
Two of those corrections kept coming back by hand, so they live here as code.

Neither is enforced on read or write. A map that came from SnapGene is written back exactly as
SnapGene had it; these are for maps **this package builds**.

```python
from pysnapgene import absorb_stop, mutation_features, mutations, read_snapgene, write_snapgene

record = read_snapgene("P0082.dna")
absorb_stop(record)
# StopAbsorbed(extended=['TwinStrep'], dropped=['stop'])

record.features += mutation_features(
    record, native_283_465, supplied_283_465, cds=(4007, 4556), first=283, skip={283}
)
write_snapgene(record, "P0082.dna")
```

## A stop codon is not a feature

Annotating one changes nothing about the construct and costs a row in SnapGene's feature list, a
colour, and a line in every table built off the map. The codon belongs to the last thing
translated — for a tagged construct, the tag — so the coding feature is extended over it and the
separate label goes.

`absorb_stop(record)` edits the record in place and returns what it changed. What triggers it is a
feature that **is** a stop codon: three bases reading `TAA`, `TAG` or `TGA` along its own strand,
with a type outside `types` (default `("CDS",)`). The coding feature ending exactly where that
stop begins, on the same strand and in the same frame, grows over it; the stop's feature is
deleted.

Nothing happens without such a feature, and that is deliberate. A real map is full of coding
features that happen to be followed by three bases reading `TGA` — pET-28's own C-terminal His
tag, downstream of the insert's stop, is one — and extending those would rewrite an inherited
annotation to disagree with every other copy of that vector. `labels=["TwinStrep"]` asks for it
anyway, by name.

Running it twice changes nothing the second time: a feature already ending on a stop codon is left
alone. A feature crossing the origin is skipped, because extending one means choosing which of its
two spans grows and that wants a person looking at it.

## A residue that differs from the reference gets a box

A construct built from a supplied sequence that is not quite the database entry — a removed
cysteine, a cloning scar, a point mutant — carries that difference for the rest of its life.
Written only in the notebook it is lost the moment someone opens the map on its own, so each
differing residue gets a box over its codon, labelled the way a mutation is normally written:
`C285S`.

```python
mutations("RTCAVHITL", "GTSAVHITL", first=283)
# [Mutation(position=283, reference='R', observed='G'),
#  Mutation(position=285, reference='C', observed='S')]
```

`mutations` compares residue to residue and does **not** align: the case it is for is a supplied
sequence meant to *be* a span of the reference, and a length mismatch is a different problem that
raises rather than being guessed at. `first` is the reference number of the first residue, so
TRIM21 283–465 is `first=283`.

`mutation_features(record, reference, observed, cds=(start, end), first=283)` turns those into
features:

- one `misc_feature` per difference, spanning just that codon,
- labelled `C285S`, coloured SnapGene yellow (`MUTATION_COLOR`),
- **with no strand**, so SnapGene draws a box: a point annotation has no direction.

`cds` is the half-open span of the coding feature holding `observed`, in the record's coordinates;
`cds_strand=-1` reads the codons from the other end. Every codon is translated out of the record
and checked against the residue it is supposed to be, so an off-by-one in `cds` or `first` raises
instead of drawing a box over the wrong codon — a mistake that is invisible on the map and
permanent in the file.

`skip={283}` drops a position by reference number, for a difference that has been looked at and
deliberately not annotated — an N-terminal cloning scar, say. Passing one is a decision; record
why where you pass it.
