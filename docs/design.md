# `pysnapgene.design` — protein to orderable DNA

Turn a parts list into one DNA sequence, deterministically; score it the way a synthesis vendor
does; and find and remove the repeats that let a designed plasmid recombine with itself.

[← back to the README](../README.md)

```python
from pysnapgene.design import CodonUsage, build_dna, protein, frozen

usage = CodonUsage.from_csv("ecoli_codon_usage.csv")   # codon, amino_acid, fraction
```

## `build_dna`: the whole step, in one call

```python
design = build_dna(
    [
        frozen("overhang", "AATTGGTCTCAAGGA"),      # kept verbatim
        protein("tag_a", "VTGYRLFEEIL"),
        frozen("ccdB", cassette),                   # its own BsaI sites are left alone
        protein("tag_b", "VTGYRLFEEIL", unlike=["tag_a"]),
    ],
    usage,
    forbidden=["GGTCTC"],
)
design.sequence, design.part("tag_b"), design.spans, design.issues
print(design.report())
```

**Nothing is sampled.** Each codon is the first in a total order — fewest bases shared with the
copies named in `unlike`, then fewest bases repeated from what is already built, then commonest
codon, then alphabetical — so the same parts give the same DNA on any machine. There is no seed
to record and no run to repeat before ordering.

Three arguments carry the design decisions:

* `protein(name, peptide, unlike=[...])` — `unlike` names earlier parts this one should share as
  little as possible with. Use it for the second copy of anything appearing twice. It is the
  difference between a construct a vendor quotes as standard and one it quotes as complex: see
  *Why two copies of one protein are the hard case* below.
* `frozen(name, dna)` — a cassette, overhang, promoter or backbone kept exactly as given. Frozen
  parts are **scanned** like everything else, so a repeat against a backbone is still found, but
  no edit may touch them. `forbidden` is not applied to them either: a ccdB cassette flanked by
  its own BsaI sites is the normal case, and rewriting it would be wrong.
* `rules` / `ignore` — which vendor rules to hold the result to, and which to skip. After
  encoding, `build_dna` calls `fix_complexity` until the rules pass or nothing more can be done.

What it will not do: change the protein, reorder parts, or insert or delete a base. A construct
whose complexity is architectural comes back still flagged, with `issues` saying which rule — the
remedy for that is a design decision, not a codon.

## Checking a sequence the way a vendor does

```python
from pysnapgene.design import complexity_report, summarise, TWIST_GENE_FRAGMENT

for issue in complexity_report(sequence, TWIST_GENE_FRAGMENT):
    print(issue)       # homology at 2-515 and 1005-1518: 514 bp region 84 % identical ...
print(summarise(sequence))
```

`Rules` is a `NamedTuple` of thresholds, so one knob is `TWIST_GENE_FRAGMENT._replace(
max_repeat_density=0.12)`. The defaults model the warnings Twist returns on gene fragments:
length 300–5000 bp, no more than 15 % of the sequence inside a repeat of 9 bp or longer, no
inexact repeat over 70 % identical across 100 bp or with a duplex Tm at or above 68 °C, overall
GC 25–65 % and **80 % at most in any 50 bp window**, and homopolymers of 13 or less. They are an
approximation: the vendor scores with a model it does not publish, so a sequence that passes here
can still be quoted as complex. What they are reliable for is **comparison** — a sequence that
scores better here is better by the measures the vendor names.

`score(sequence, rules)` collapses the report to one number (0 is clean) by summing how far each
issue is past its limit, which is what `fix_complexity` minimises. The individual measures are
public too: `repeat_density`, `exact_repeats`, `homologous_regions`, `duplex_tm`, `gc_fraction`,
`homopolymers`.

### Where the GC window and the repeat length come from

Two of those numbers are measured rather than read off a datasheet. Twist's report on a 1133 bp
gene fragment ordered on 2026-11-03 — quoted **medium complexity, orderable** — listed exactly
two things:

```
50bp windowed GC% is over 80%   — 1 instance
Repeat region detected          — 4 instances
```

Both counts fall out of this module exactly: one 50 bp window over 80 % GC once overlapping
windows are merged into a region, and four maximal exact direct repeats of at least 9 bp. That is
why `max_window_gc` is `0.80`, not the `0.90` Twist's *complex gene* page quotes — that page
describes a different product. One calibration point is one calibration point; if a later report
disagrees, the thresholds here are what is wrong.

### Rules broken, and things merely mentioned

A repeat of 9 bp is near chance level — a random 1.1 kb sequence carries about 2.4 of them — so
the vendor lists them and sells you the fragment anyway. Treating them as rules broken would make
every clean design look dirty and send `fix_complexity` chasing noise, so they come back
separately:

```python
from pysnapgene.design import complexity_report, notices, summarise, TWIST_QUIET

complexity_report(sequence)   # what is broken.  Drives score() and fix_complexity()
notices(sequence)             # what the vendor will mention and allow
print(summarise(sequence))    # both, under separate headings
```

`notices` is for the order record: when the vendor's report says four and `notices` says four,
the two are describing the same sequence — and when it says five, something is in the design that
was not there before. Repeats long enough to break `max_exact_repeat` are left out, because
`complexity_report` already has them.

If a silent report is worth the codons, build against **`TWIST_QUIET`**: the same rules with every
noticeable repeat promoted to a rule, which is one `_replace` of `max_exact_repeat`. It costs
edits and cannot always be reached — a 9 bp repeat inside a `frozen` cassette is not removable at
all, and at that length one can reappear as fast as another is broken — so it is a separate
ruleset rather than the default. On the fragment above it cleared three of the four repeats with
three bases changed; the fourth was inside a reused element.

### A GC window inside a frozen part

GC windows are the one place `score` does not count one term per issue. `complexity_report` merges
a run of offending windows into a single issue carrying the worst value, which is what a reader
wants; `score` counts them window by window, because a region whose worst window is 82 % usually
has several at 82 %, and a repair that only moves one of them would otherwise look like no
progress at all and stop a base short.

What `fix_complexity` cannot do is re-spell a `frozen` part, and a GC spike is very often *in*
one: a Gly/Ser linker spelled `GGC`/`AGC` runs over 80 % GC on its own, and that spelling is
usually inherited from an earlier plasmid on purpose. The report says so rather than silently
rewriting it. Pass the part as `frozen(name, dna, editable=True)` to allow the repair in — on the
Twin-Strep tag above, **one base** took the window from 82 % to inside the limit with the protein
and the rest of the spelling untouched.

## What to upload: a gene fragment is not a clonal gene

The same DNA is sold in two shapes, and the order forms take **different sequences**.

A **gene fragment** arrives as linear DNA in a tube, so whatever is uploaded is what arrives.
The design carries its own cloning handles: a restriction site at each end, with a short pad
outside each one so the enzyme has somewhere to sit. `build_dna` is usually given those as
`frozen` parts, and the digest that follows consumes them.

A **clonal gene in the vendor's vector** is cloned for you, into a backbone the vendor has
already cut. The handles are theirs. The upload is only what sits *between* the two cut sites —
and for `NdeI` that means the `ATG` inside `CATATG` is the vector's, not the insert's.

`vendor_insert` is the trim between the two:

```python
from Bio.Restriction import NdeI, XhoI
from pysnapgene.design import vendor_insert

upload = vendor_insert(FRAGMENT, NdeI, XhoI, in_frame=True)
len(FRAGMENT), len(upload.insert)       # (1133, 1098)
upload.head + upload.insert + upload.tail == FRAGMENT     # True
```

It refuses the ways this goes silently wrong: a site that is missing, a site that occurs twice
(including one spelled on the bottom strand), the two sites given in the wrong order, and — with
`in_frame=True` — an insert that is not a whole number of codons, which is what an upstream site
supplying the start codon makes fatal.

**Why it is worth a function.** Uploading a gene-fragment design to a clonal-gene order is
accepted without complaint and produces a plasmid that looks approximately right. On a real
order (`261103_SmBiT-TRIM21`, into Twist's `pET-29b(+) NdeI_XhoI`) the vendor's preview of the
finished plasmid showed the 1133 bp upload spliced in whole, which meant a duplicated ribosome
binding site, 19 bases between the vector's `ATG` and the real start of the coding sequence — so
translation from that `ATG` ran 15 residues into a stop codon — and two `XhoI` sites 16 bp apart,
which costs the diagnostic digest as well as the site's uniqueness. None of it shows up in a
length check: the product was 6370 bp where the design says 6335.

## The vendor scores the insert where it lands

A complexity report on a clonal gene is not a report on the upload. The vendor scores the
sequence it is about to build, junctions included, so a flag can belong to the insert, to the
backbone, or to the seam between them — and only the first kind is yours to design away.

`in_context` makes the distinction:

```python
from pysnapgene.design import in_context

report = in_context(upload.insert, upstream=vector_5, downstream=vector_3)
report.inside      # wholly within the upload: re-spell these
report.junction    # one foot outside: the context put them there
report.whole       # length, overall GC, repeat density -- measured on the upload alone
```

Issues touching neither the insert nor its junctions are dropped; `sequence` and `offset` map
any of them back to the vendor's own coordinates.

**Why it is worth a function.** Twist's report on `261103_SmBiT-TRIM21` listed four "Repeat
region detected" instances, at 25-43, 44-62, 1161-1176 and 1177-1192. Those are not four
repeats: they are two, of 19 bp and 16 bp, each listed once per copy — and in both cases one
copy was in the upload and the other in the backbone. The upload scored on its own breaks no
repeat rule at all, so the obvious check says the sequence is clean and the vendor is being
fussy. It was not: those two were the gene-fragment pads duplicating the vector's ribosome
binding site and its `XhoI`/His junction, and they went away with `vendor_insert`, leaving one
real flag — a 50 bp window at 82 % GC, inside the insert, fixed by one synonymous base.

A warning about the arithmetic of coincidence. The same sequence happens to contain exactly
four maximal exact direct repeats of at least 9 bp, so a count of `notices()` also came to
four, and the two reports were briefly taken to be the same four. Counts are not evidence;
spans are. Where a vendor gives coordinates, check them.

## Why two copies of one protein are the hard case

Two independently optimised spellings of one 157 aa protein share no run longer than 12 bp and
are still **79 % identical base for base**. An exact-repeat search sees nothing; a vendor sees one
long repeat region, and a cell sees a recombination substrate.

`identity(a, b)` measures it, and `homologous_regions` finds such regions without an alignment, by
scanning every offset that carries a shared k-mer seed. `unlike` drives it down — but only so far:

```python
identity_floor("VFTLEDFVGDWEQ...", usage)     # 0.61
```

`identity_floor` is the lowest identity two spellings of that protein could possibly have. Met and
Trp have one codon each, and in most families the first two bases are fixed by the amino acid, so
a typical floor is around 60 %, not 0. Compute it before trying to drive two copies further apart:
if the measured identity is already at the floor, no codon choice will improve it.

## Repairing a sequence you already have

```python
fixed = fix_complexity(sequence, editable_spans, usage, forbidden=["GGTCTC"])
fixed.sequence, fixed.edits, fixed.issues
```

Each round takes the worst remaining issue, walks the codons inside it and inside its partner
region, and takes the **first** swap that lowers the score — first in a fixed order: by position,
then by codon usage, then alphabetically. First rather than best keeps the edit count down and
the run time proportional to the number of edits, and because the order is total the result is
still reproducible. An issue no single codon can improve is reported, not raised.

`editable` lists half-open `(start, end)` spans that may change, each starting on a codon
boundary; everything outside them is protected.

## Codon optimisation, one element at a time

`codon_optimize` predates `build_dna` and is still the direct way to spell a single element.
`codon_optimize(protein, usage, ...)` samples codons in proportion to their usage and keeps the
best of `tries` attempts, or takes the commonest codon everywhere with `argmax=True`. Two
arguments matter more than the rest:

* `forbidden` — motifs to keep out, checked on **both strands**, so passing `["GGTCTC"]` excludes
  `GAGACC` as well. This is how an internal BsaI site is kept out of a Golden Gate part.
* `avoid` — sequences the result should resemble as little as possible. *Best* means the shortest
  substring shared with anything in `avoid`, which is what you want when the same element appears
  twice in one construct:

```python
first = codon_optimize("LEVLFQGP", usage, forbidden=["GGTCTC"])
second = codon_optimize("LEVLFQGP", usage, avoid=[first.dna], forbidden=["GGTCTC"])
second.shared        # longest run the two spellings share, in bp
```

`CodonUsage` also answers the ordinary questions directly: `codons(aa, min_fraction=…)` commonest
first, `best(aa)`, `fraction(codon)`, and `synonyms(codon)`. A `min_fraction` that would exclude
every synonym still returns the commonest one, because a protein has to be encodable.

## Repeats

Why this matters: a plasmid carrying the same sequence twice can recombine across the two copies
and delete everything between them. When what sits between them is the counter-selection marker,
the deletion product survives selection and grows like a real clone, so the repeat has to be
designed out rather than screened out.

`longest_repeat(sequence, min_length)` returns the longest substring occurring at least twice, as
`(motif, first, second)`, or `None`. Pass `circular=True` for a plasmid, where a repeat can
straddle the origin — a linear search cannot see those.

`longest_shared_substring(a, b)` answers the related but different question: the longest sequence
shared between two *regions*, with its position in each. "Is the same sequence present on both
sides of a cassette" is not the same question as "does this plasmid contain a repeat", and only
the first predicts a counter-selection escaper. It binary-searches the length over k-mer sets, so
it works on two 6 kb arms where a quadratic dynamic program does not.

`break_repeats(sequence, editable, usage, max_length=13)` removes repeats with minimal synonymous
edits: one codon at a time, working outwards from the middle of the repeat so it is split rather
than trimmed. `editable` is a list of half-open `(start, end)` spans that may be changed, each
starting on a codon boundary; everything else — a preserved cassette, a backbone — is left alone.
A repeat with no editable position in either copy is returned in `.unfixable` rather than raising,
because the fix is then a design decision.

```python
result = break_repeats(plasmid, editable_spans, usage, max_length=13,
                       forbidden=["GGTCTC"])
result.sequence, result.edits, result.unfixable
```

Why 13: that is roughly where a repeat stops being expected by chance. A ~6 kb plasmid contains on
the order of 7.6 coincidental 10-mers but only ~0.1 coincidental 13-mers, so 13 bp is about the
shortest limit reachable by design. `DEFAULT_REPEAT_LIMIT` holds it.

## Inexact repeats at vendor scale: `near_repeats`

`homologous_regions` answers "are two long stretches similar". It slides a fixed 100 bp window, so
it cannot see anything shorter, and it is ungapped. Both limits cost a real order: Twist quoted
the 261113 array *Complex* for a repeat this module reported nothing about — 23 bp, 78 % identical,
and **out of register**, because the two copies were different WD40 blades and blades differ in
length. `near_repeats` is the search for that:

```python
from pysnapgene.design import near_repeats, TWIST_DEREPEAT

for hit in near_repeats(sequence, min_length=18, min_identity=0.70, seed=7, max_gap=3):
    print(hit.first, hit.second, hit.length, hit.identity, hit.gaps, hit.tm)
```

Every maximal exact `seed`-mer pair anchors one banded local alignment, so cost scales with the
number of anchors rather than the length of the sequence. Two details matter more than they look:

* **It reports the best sub-window, not the whole alignment.** A local alignment extends while
  extension still pays, which at match 2 / mismatch −3 is down to 60 % identity — so a 20 bp core
  at 80 % drags in 20 bp of 60 % flank and comes back as 40 bp at 70 %, under any threshold worth
  setting. Seven real repeats on 261113 hid that way before this was fixed.
* **`repeat_anchor` is the blind spot.** An offset is only examined when the copies share an exact
  match that long. 23/30 matches average a 3.75 bp run, so a 30 bp region at 77 % often carries no
  8-mer at all, and one such repeat survived an entire de-repeat pass on 261113. 7 found it; 6
  finds ~150 more across that plate, mostly chance, and costs the repair four fragments.

### Two presets, because prediction and defence are different jobs

`TWIST_GENE_FRAGMENT` is a **vendor model**: 20 bp at 80 % identity, where chance mostly does not
reach (3 of 40 random 1.1 kb sequences, against 12 at 18 bp/75 %). Its honest limit is that it does
not reach the 23 bp, 78 % repeat the vendor actually flagged — at that length a repeat that weak is
itself near chance, so no identity threshold both catches it and leaves random DNA alone. Whatever
the portal measures to get "Tm ≥ 68 °C", it is not base identity.

`TWIST_DEREPEAT` is for designing *away* from a flag you cannot reproduce: 18 bp at 70 %, anchor 7.
It fires on random sequence, so a clean report against it means "stricter than the vendor asked",
never "the vendor will pass this" — assert against the vendor model and report this one. The cost
is about 0.3 % of bases: on 261113's 92 fragments it reached 91 of 92 for 264 edits in 39,541 bp.

The 92nd is the shape of the failure rather than a tuning problem. `SPAG6_trunc86` is an
armadillo-repeat protein whose blades force a DNA repeat the repair drives *to* the threshold and
no further, at every threshold from 0.70 to 0.75: on the limit an issue's excess is zero so only
`ISSUE_FLOOR` is at stake, and the window widens to wherever the threshold still holds, so one
codon swap relocates it instead of removing it. Check `identity_floor` before calling such a
residue fixable.

## Limitations

* Only **direct** repeats on the same strand are found; inverted repeats and hairpins are not
  modelled, by either the repeat search or the complexity rules.
* `homologous_regions` is **ungapped** — right for two spellings of one protein, which stay in
  register, wrong for two blades of one protein, which do not — and only examines offsets carrying
  an exact seed match, so homology spread evenly enough to leave no 9-mer is missed. Lower `seed`
  to find it, at a cost in speed. Use `near_repeats` instead below 100 bp.
* `near_repeats` inherits that seed dependency at `repeat_anchor`, and the repair pass can stall on
  an issue sitting exactly on its limit. Both are described above.
* The vendor rules are read off a vendor's warning messages and public guidance, not from its
  screener. Treat a clean report as "better than the version that was flagged", not as a quote.
* The repeat threshold assumes roughly uniform base composition. A match inside a homopolymer or
  other low-complexity run is far likelier by chance than the 13 bp figure implies, and slipped-
  strand mispairing is a different mechanism from homologous recombination.
* Everything here works on plain strings, not `SeqRecord`s: pass a map read with `read_snapgene`
  in as `str(record.seq)`.
