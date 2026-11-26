"""Turn a designed fragment into the sequence a vendor's order form actually wants.

A synthesis vendor sells the same DNA in two shapes, and they take **different uploads**:

*gene fragment*
    Linear DNA in a tube. Whatever is uploaded is what arrives, so the design carries its own
    cloning handles: a restriction site at each end, usually with a few bases of padding
    outside them, because the enzyme needs somewhere to sit. The handles are consumed by the
    digest that goes with it.

*clonal gene in the vendor's vector*
    The vendor clones it for you, into a backbone they have already cut. Here the handles are
    **theirs**: the upload is only what sits *between* the two cut sites, and the sites
    themselves -- with, for ``NdeI``, the ``ATG`` inside ``CATATG`` -- come from the vector.

Uploading a gene-fragment design to a clonal-gene order puts a second copy of each site, and
the padding, inside the product. What that costs is not subtle. For one real order
(``261103_SmBiT-TRIM21``, into Twist's ``pET-29b(+) NdeI_XhoI``) the vendor's own preview of
the finished plasmid showed the 1133 bp upload spliced in whole, which meant:

* the 13 bp 5' pad duplicated the vector's ribosome binding site and put 19 bases between the
  vector's ``ATG`` and the real start of the coding sequence, so translation from that ``ATG``
  ran 15 residues into a stop codon;
* two ``XhoI`` sites instead of one, 16 bp apart, so the site is no longer unique and the
  diagnostic digest no longer means anything.

:func:`vendor_insert` is the trim, and it refuses the cases that are silently wrong: a site
that is missing, a site that occurs twice, the two sites in the wrong order, and -- when asked
-- an insert that is not a whole number of codons.

>>> from Bio.Restriction import NdeI, XhoI
>>> fragment = "AGAAGGAGATATACAT" + "ATG" + "GGCAGC" + "TAA" + "CTCGAG" + "CACCACCACC"
>>> upload = vendor_insert(fragment, NdeI, XhoI, in_frame=True)
>>> upload.insert
'GGCAGCTAA'
>>> len(upload.head), len(upload.tail)      # the handles the vendor supplies instead
(19, 16)
"""

from __future__ import annotations

from typing import NamedTuple

from .complexity import (
    LOCAL_KINDS,
    TWIST_GENE_FRAGMENT,
    WHOLE_SEQUENCE_KINDS,
    Issue,
    Rules,
    complexity_report,
)

__all__ = ["InContext", "VendorInsert", "in_context", "vendor_insert"]

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def _reverse_complement(dna: str) -> str:
    return dna.translate(_COMPLEMENT)[::-1]


def _site_of(enzyme: object) -> str:
    """Accept a recognition sequence or a Bio.Restriction enzyme."""
    site = enzyme if isinstance(enzyme, str) else getattr(enzyme, "site", None)
    if not site:
        raise TypeError(f"{enzyme!r} is neither a recognition sequence nor an enzyme with .site")
    return str(site).upper()


class VendorInsert(NamedTuple):
    """The sequence to upload, and the two handles taken off it to get there.

    ``head + insert + tail`` is the fragment it came from, so nothing is lost silently.
    """

    insert: str
    head: str
    tail: str
    left_site: str
    right_site: str

    def __len__(self) -> int:
        return len(self.insert)


def _single_occurrence(sequence: str, site: str, name: str) -> tuple[int, int]:
    """Half-open span of the one place `site` occurs, counting both strands."""
    rc = _reverse_complement(site)
    hits = sorted(
        {
            i
            for i in range(len(sequence) - len(site) + 1)
            if sequence.startswith(site, i) or sequence.startswith(rc, i)
        }
    )
    if not hits:
        raise ValueError(
            f"the {name} site {site} is not in the fragment. A clonal-gene order is cut at "
            f"sites the design has to contain; check the fragment and the chosen vector agree"
        )
    if len(hits) > 1:
        raise ValueError(
            f"the {name} site {site} occurs {len(hits)} times, at {[h + 1 for h in hits]}. "
            f"Which pair of sites the vendor cuts at would be a guess; remove the internal "
            f"copies from the coding sequence first (see pysnapgene.design.site_free)"
        )
    return hits[0], hits[0] + len(site)


def vendor_insert(
    fragment: str, left: object, right: object, *, in_frame: bool = False
) -> VendorInsert:
    """The part of `fragment` a clonal-gene order wants: strictly between the two sites.

    `left` and `right` are recognition sequences, or Bio.Restriction enzymes to read them
    off. Both are looked for on both strands and must occur exactly once in the whole
    fragment -- the padding outside them included, since a pad that happens to recreate a
    site is exactly the kind of thing that makes a vendor cut in the wrong place.

    Pass ``in_frame=True`` when the upstream site supplies the start codon, as ``NdeI``'s
    ``CATATG`` does: the insert then has to be a whole number of codons or everything
    downstream of the vendor's ``ATG`` is out of frame.
    """
    fragment = fragment.upper()
    left_site, right_site = _site_of(left), _site_of(right)
    _, left_end = _single_occurrence(fragment, left_site, "upstream")
    right_start, _ = _single_occurrence(fragment, right_site, "downstream")
    if right_start < left_end:
        raise ValueError(
            f"the downstream site {right_site} ends before the upstream site {left_site} "
            f"begins, so there is nothing between them. The two arguments are in the order "
            f"the vendor's vector reads them, not the order they were typed"
        )

    insert = fragment[left_end:right_start]
    if in_frame and len(insert) % 3:
        raise ValueError(
            f"the insert is {len(insert)} bp, which is not a whole number of codons "
            f"({len(insert) % 3} base(s) over). The vendor supplies the start codon inside "
            f"{left_site}, so this would shift everything after it out of frame"
        )
    return VendorInsert(insert, fragment[:left_end], fragment[right_start:], left_site, right_site)


class InContext(NamedTuple):
    """A vendor's complexity report on an insert, split by what it is actually about.

    ``sequence`` is ``upstream + insert + downstream`` and ``offset`` is where the insert
    starts in it, so an issue's coordinates can be turned back into the vendor's.
    """

    sequence: str
    offset: int
    #: issues lying wholly within the insert -- the ones re-spelling it can fix
    inside: list[Issue]
    #: issues with a foot outside it: a repeat whose other copy is in the vector, a GC
    #: window straddling the junction. Re-spelling the insert may move these but the
    #: context put them there, and for a vendor's own cloning handles they are unavoidable
    junction: list[Issue]
    #: issues about the upload as a whole -- its length, its overall GC, its repeat
    #: density. Measured on the insert alone, because that is what they describe
    whole: list[Issue]

    @property
    def issues(self) -> list[Issue]:
        """All of them, worst first, the way :func:`complexity_report` orders its own."""
        return sorted(
            self.inside + self.junction + self.whole,
            key=lambda issue: (-issue.excess, issue.kind, issue.start),
        )


def _spans(issue: Issue) -> list[tuple[int, int]]:
    spans = [(issue.start, issue.end)]
    if issue.partner >= 0:
        spans.append((issue.partner, issue.partner + (issue.end - issue.start)))
    return spans


def in_context(
    insert: str,
    upstream: str = "",
    downstream: str = "",
    rules: Rules = TWIST_GENE_FRAGMENT,
) -> InContext:
    """Score `insert` where it will land, and say which complaints are its own.

    A vendor checking a clonal gene does not score the upload in isolation: it scores the
    sequence it is about to build, junctions included. So a perfectly clean insert can come
    back flagged for a repeat it shares with the backbone -- including, for a clonal-gene
    order, the vendor's *own* cloning handles, which by construction duplicate the vector
    they anneal to. Those are not defects to design away, and telling them apart from the
    ones that are is the whole point of this function.

    `upstream` and `downstream` are the vector sequence either side of where the insert
    goes; for a circular plasmid, pass as much of each as the longest rule looks at --
    a few hundred bases is plenty. Issues touching neither the insert nor its junctions
    are dropped, since they are the backbone's business.

    >>> vector_5 = "TTTAACTTTAAGAAGGAGATATACATATG"
    >>> vector_3 = "CTCGAGCACCACCACCACCACCACTGA"
    >>> gene = ("GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG"
    ...         "CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTA")
    >>> clean = in_context(gene, vector_5, vector_3)
    >>> clean.inside, clean.junction
    ([], [])

    The vector's own His tag repeats itself, and is dropped: it is downstream of the insert
    and nothing about the upload will change it. Put the vector's handle *inside* the upload,
    as a gene-fragment design does, and the junction lights up while the insert on its own
    still looks clean:

    >>> padded = in_context("AGAAGGAGATATACATATG" + gene, vector_5, vector_3)
    >>> [str(issue) for issue in padded.junction]
    ['exact_repeat at 11-29 and 30-48: 19 bp exact direct repeat, Tm 47 C']
    >>> padded.inside
    []
    """
    insert, upstream, downstream = insert.upper(), upstream.upper(), downstream.upper()
    sequence = upstream + insert + downstream
    start, end = len(upstream), len(upstream) + len(insert)

    inside: list[Issue] = []
    junction: list[Issue] = []
    for issue in complexity_report(sequence, rules, ignore=WHOLE_SEQUENCE_KINDS):
        spans = _spans(issue)
        if not any(left < end and right > start for left, right in spans):
            continue
        whole_thing = all(left >= start and right <= end for left, right in spans)
        (inside if whole_thing else junction).append(issue)

    return InContext(
        sequence, start, inside, junction, complexity_report(insert, rules, ignore=LOCAL_KINDS)
    )
