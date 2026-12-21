"""Built-in rule functions.

These use the same API as user functions (see dram_rules.rules_api), so this
file doubles as a set of examples. `not`, `&` and `|` are part of the rule
language itself (see rules.py), since they work on row filters as well as
per-sample values.
"""

from __future__ import annotations

from typing import Literal

import polars as pl

from dram_rules.rules_api import (
    Column,
    GeneSet,
    GeneSetGenes,
    Op,
    PerSample,
    RowFilter,
    Rows,
    RuleError,
    rule_function,
)


@rule_function
def percent(n: int, genes: GeneSet) -> PerSample:
    """At least `n` percent of the set's parts are present."""
    return genes.present.mean(axis=1) >= n / 100.0


@rule_function
def at_least(
    n: int, genes: GeneSet, mode: Literal["PRESENCE", "COUNTS"] = "PRESENCE"
) -> PerSample:
    """PRESENCE: at least `n` of the set's parts are present.
    COUNTS: the parts' hit counts add up to at least `n`."""
    hits = genes.counts if mode == "COUNTS" else genes.present
    return hits.sum(axis=1) >= n


@rule_function(needs_columns=("taxonomy",))
def tax(rows: Rows, label: str, regex: bool = False) -> PerSample:
    """Any of the sample's rows has a taxonomy containing `label` (plain text
    unless `regex=true`)."""
    matches = pl.col("taxonomy").cast(pl.String).str.contains(label, literal=not regex)
    return rows.per_sample(matches.any(), fill=False)


@rule_function
def filter_contains(col: Column, text: str, regex: bool = False) -> RowFilter:
    """Rows whose `col` contains `text` (plain text unless `regex=true`)."""
    return pl.col(col).cast(pl.String).str.contains(text, literal=not regex)


@rule_function
def filter_compare(col: Column, op: Op, value: float) -> RowFilter:
    """Rows whose numeric `col` compares to `value` with `op`, e.g. `>=`."""
    return op(pl.col(col).cast(pl.Float64), value)


@rule_function
def count_rows(rows: Rows, op: Op, n: float) -> PerSample:
    """The sample's number of rows compares to `n` with `op`."""
    return op(rows.per_sample(pl.len(), fill=0), n)


@rule_function
def sum_column(rows: Rows, col: Column, op: Op, value: float) -> PerSample:
    """The total of `col` over the sample's rows compares to `value` with `op`."""
    return op(rows.per_sample(pl.col(col).cast(pl.Float64).sum(), fill=0.0), value)


@rule_function(needs_columns=("scaffold", "gene_number"))
def cluster(
    rows: Rows,
    width: int,
    genes: GeneSetGenes,
    n: int = 0,
    mode: Literal["PRESENCE", "COUNTS"] = "PRESENCE",
) -> PerSample:
    """Some `width` genes in a row on one contig hold at least `n` of the set's
    parts (0: all of them). COUNTS: at least `n` of those genes hold any part."""
    n = n or len(genes.labels)
    if width < 1:
        raise RuleError(f"cluster(): width must be at least 1 gene, got {width}")
    if n > (most := len(genes.labels) if mode == "PRESENCE" else width) or n < 0:
        raise RuleError(f"cluster(): n={n} can never hold; it must be 0 to {most}")
    # A sample can hold several genomes, and at the gene level is one gene.
    contig = list(dict.fromkeys([rows.sample_col, "genome", "scaffold"]))
    gene = list(dict.fromkeys([rows.sample_col, "genome", "query_id"]))
    # gene_number, not row order: a filter or a sample may have dropped genes between.
    position = pl.col("gene_number").cast(pl.Int64)
    counted = pl.col("part" if mode == "PRESENCE" else "gene_number")
    found = (
        rows.df.lazy()
        .select(*gene, "scaffold", position)
        .join(genes.genes.lazy(), on=gene)
        .drop_nulls()  # a tRNA has no position
        .sort(*contig, "gene_number")
        .rolling("gene_number", period=f"{width}i", group_by=contig)
        .agg(n=counted.n_unique())
        .filter(pl.col("n") >= n)
        .collect()
    )
    return pl.Series(rows.samples).is_in(found[rows.sample_col].implode()).to_numpy()
