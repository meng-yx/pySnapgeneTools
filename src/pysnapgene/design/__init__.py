"""Sequence design: codon optimisation and repeat removal.

>>> from pysnapgene.design import CodonUsage, codon_optimize, longest_repeat
>>> usage = CodonUsage.from_csv("ecoli_codon_usage.csv")
>>> first = codon_optimize("GGGSGGSDGG", usage, forbidden=["GGTCTC"])
>>> second = codon_optimize("GGGSGGSDGG", usage, avoid=[first.dna], forbidden=["GGTCTC"])
>>> second.shared        # longest substring the two spellings share
6
"""

from __future__ import annotations

from .build import (
    Design,
    Part,
    build_dna,
    fix_complexity,
    frozen,
    identity,
    identity_floor,
    protein,
)
from .codons import CodonChoice, CodonUsage, codon_optimize, site_free, translate
from .complexity import (
    ISSUE_FLOOR,
    TWIST_DEREPEAT,
    TWIST_GENE_FRAGMENT,
    TWIST_QUIET,
    Homology,
    Issue,
    NearRepeat,
    Rules,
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
from .order import InContext, VendorInsert, in_context, vendor_insert
from .repeats import (
    DEFAULT_REPEAT_LIMIT,
    Repeat,
    RepeatEdits,
    break_repeats,
    longest_common_substring,
    longest_repeat,
    longest_shared_substring,
)

__all__ = [
    "Part",
    "protein",
    "frozen",
    "Design",
    "build_dna",
    "fix_complexity",
    "identity",
    "identity_floor",
    "Rules",
    "TWIST_GENE_FRAGMENT",
    "TWIST_QUIET",
    "TWIST_DEREPEAT",
    "Issue",
    "Homology",
    "complexity_report",
    "notices",
    "summarise",
    "score",
    "repeat_density",
    "exact_repeats",
    "homologous_regions",
    "near_repeats",
    "NearRepeat",
    "duplex_tm",
    "nearest_neighbour_tm",
    "repeat_tm",
    "ISSUE_FLOOR",
    "gc_fraction",
    "homopolymers",
    "CodonUsage",
    "CodonChoice",
    "codon_optimize",
    "translate",
    "site_free",
    "vendor_insert",
    "VendorInsert",
    "in_context",
    "InContext",
    "Repeat",
    "RepeatEdits",
    "DEFAULT_REPEAT_LIMIT",
    "longest_repeat",
    "longest_common_substring",
    "longest_shared_substring",
    "break_repeats",
]
