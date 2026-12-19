"""Heatmaps: what each heatmap of a sheet's Rule Results shows, ready to draw,
for any renderer (the Bokeh figures today). No plotting library is imported."""

from __future__ import annotations

from dataclasses import dataclass

import polars as pl

from dram_rules.definitions import (
    DEFAULT_LABEL_COLUMN,
    TAXONOMY_RANKS_REGEX,
    TIER_COLUMN,
)
from dram_rules.rule_parser.rules import RuleResults

# The colour option drawing each Group's Presence or Coverage.
PRESENCE = "presence/coverage"
# Completeness and Contamination's title, label and value columns.
META_TITLE = "Meta"
META_LABEL = DEFAULT_LABEL_COLUMN
META_VALUE = "value"


@dataclass(frozen=True)
class View:
    """What to show: the Evaluation Level ("genome" or "sample") on the y axis,
    PRESENCE or an abundance column as colour, and the filters."""

    level: str
    color: str = PRESENCE
    # Coverage below this draws as 0.
    min_coverage: float = 0
    # Lineages of the genomes to show; None for every genome. Genomes without a
    # taxonomy always show.
    taxa: list[str] | None = None
    # Label the genomes "<taxon at this rank> | <genome>" (TAXONOMY_RANKS_REGEX).
    taxonomy_rank: str | None = None


@dataclass(frozen=True)
class Heatmap:
    """One Group's heatmap: `df` sorted by y, colour range 0 to `c_max`."""

    title: str
    df: pl.DataFrame
    x: str
    y: str
    color: str
    tooltips: list[str]
    c_max: float | None = 1


def color_options(dfs: dict[str, RuleResults]) -> dict[str, list[str]]:
    """Per Evaluation Level, the colours it can be drawn in."""
    return {
        level: [PRESENCE, *([r.abundance] if r.abundance else [])]
        for level, r in dfs.items()
    }


def frames(
    dfs: dict[str, RuleResults], meta: pl.DataFrame | None, level: str
) -> list[tuple[str, pl.DataFrame, str, str]]:
    """(title, frame, label column, value column) per Group at `level`, after
    the genomes' Completeness and Contamination at the genome level."""
    results = dfs[level]
    out = [(g, df, results.label, results.value_cols[g]) for g, df in results.items()]
    if level == "genome" and meta is not None:
        out.insert(0, (META_TITLE, meta, META_LABEL, META_VALUE))
    return out


def heatmaps(
    dfs: dict[str, RuleResults], meta: pl.DataFrame | None, view: View
) -> list[Heatmap]:
    """The heatmaps of `view`, in order; empty when no genome passes the
    filters. Meta is left out when colouring by abundance."""
    out = []
    for title, df, label, value in frames(dfs, meta, view.level):
        if view.color != PRESENCE and view.color not in df.columns:
            continue  # Completeness and Contamination have no abundances
        if (
            view.taxa is not None
            and view.level == "genome"
            and "taxonomy" in df.columns
        ):
            df = df.filter(
                pl.col("taxonomy").is_in(view.taxa) | pl.col("taxonomy").is_null()
            )
        if df.is_empty():
            continue
        tooltips = df.columns
        if TIER_COLUMN in df.columns:  # a missing value would show as "???"
            df = df.with_columns(pl.col(TIER_COLUMN).fill_null(""))
        y = view.level
        if (
            not out
            and view.level == "genome"
            and view.taxonomy_rank
            and "taxonomy" in df.columns
        ):
            df = df.with_columns(taxonomy_label=taxonomy_label(view.taxonomy_rank))
            y = "taxonomy_label"
        color, c_max = value, 1
        if view.color == PRESENCE:
            if color == "coverage_percentage" and view.min_coverage > 0:
                df = df.with_columns(
                    pl.when(pl.col(color) < view.min_coverage)
                    .then(0)
                    .otherwise(pl.col(color))
                    .alias(color)
                )
        else:
            color = view.color
            c_max = df[color].max()
            if c_max == 0:  # all 0 still needs a range
                c_max = 1
        df = df.sort(view.level, maintain_order=True, nulls_last=True)
        out.append(Heatmap(title, df, label, y, color, tooltips, c_max))
    return out


def taxonomy_label(rank: str) -> pl.Expr:
    """Y label for "Show Taxonomy on Y Axis": "<rank> | <genome>", e.g.
    "g__Escherichia | genome1", so genomes sharing a taxon keep their own
    rows. Genomes without that rank, or with an empty one ("g__"), are
    labelled by genome alone."""
    index = list(TAXONOMY_RANKS_REGEX).index(rank)
    taxon = (
        pl.col("taxonomy").str.split(";").list.get(index, null_on_oob=True)
    ).str.strip_chars()
    taxon = pl.when(~taxon.str.contains(r"^[a-z]__$")).then(taxon)
    return pl.concat_str(taxon, pl.col("genome"), separator=" | ").fill_null(
        pl.col("genome")
    )
