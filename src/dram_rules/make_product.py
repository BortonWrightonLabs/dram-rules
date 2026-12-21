"""The visualize refinement: heatmaps and tables of each rule's Presence, Coverage
and abundance per genome (and per sample, with a mapping file)."""

from __future__ import annotations

import logging
import time
from dataclasses import replace
from pathlib import Path

import panel as pn
import polars as pl

from dram_rules.apps.heatmap import Dashboard, write_heatmaps
from dram_rules.definitions import SUMMARIZE_DIR, TIER_COLUMN, VISUALIZE_DIR
from dram_rules.heatmaps import META_LABEL, META_VALUE
from dram_rules.hits import Hits
from dram_rules.processing.process_annotations import (
    build_tax_edge_df_pl,
    build_taxonomy_df_pl,
    build_tree_pl,
)
from dram_rules.rule_parser.rules import RuleResults
from dram_rules.rules_api import CompiledRules

logger = logging.getLogger(__name__)

pn.config.reuse_sessions = True
pn.config.global_loading_spinner = True


def load_sheet(
    path: Path,
    common_rules_tsv: Path,
    function_files: tuple[str, ...],
    label_col: str | None = None,
    alias_col: str | None = None,
    group_col: str | None = None,
) -> CompiledRules:
    """Compile a visualize or traits sheet; `long_name` falls back to its
    label. The label, alias and Group columns are looked up unless given."""
    compiled = CompiledRules.from_rules(
        rules_path=path,
        label_col=label_col,
        alias_col=alias_col,
        group_col=group_col,
        common_rules_path=common_rules_tsv,
        function_files=function_files,
    )
    label = pl.col(compiled.label_col)
    df = compiled.df
    if "long_name" not in df.columns:
        df = df.with_columns(long_name=label)
    return replace(compiled, df=df.with_columns(pl.col("long_name").fill_null(label)))


def visualize(
    sheets: dict[Path, tuple[Path, CompiledRules]], hits: Hits
) -> dict[Path, dict]:
    """Evaluate each sheet, `{output folder: (sheet path, compiled sheet)}`,
    for its heatmaps and tables, at the sample level too when `hits` has a
    mapping file. The taxonomy and the genomes' Completeness and Contamination
    (`meta`) are loaded once and shared. Returns each folder's `Dashboard`
    arguments; nothing is written."""
    s = time.time()
    genes = hits.genes
    anno_columns = genes.collect_schema().names()
    extra_cols = [
        col for col in ["Completeness", "Contamination"] if col in anno_columns
    ]
    meta = None
    if extra_cols:
        meta = (
            genes.unpivot(
                index="genome",
                on=extra_cols,
                variable_name=META_LABEL,
                value_name=META_VALUE,
            )
            .unique()
            .collect()
        )

    tax_df = tax_tree_data = None
    if "taxonomy" in anno_columns:
        tax_df = build_taxonomy_df_pl(genes, "genome")
        tax_edge_df, tax_df = build_tax_edge_df_pl(tax_df)
        tax_tree_data = build_tree_pl(
            tax_edge_df,
            id_cb=lambda source, child, parent_id: f"{parent_id};{child}",
        )
        if meta is not None:
            meta = tax_df.join(meta, on="genome", how="left")
    logger.info(
        f"Loaded the shared data for {len(sheets)} sheets in {time.time() - s:.1f} s"
    )

    results = {}
    for output_dir, (rules_tsv, compiled) in sheets.items():
        dfs = {}
        if hits.samples is not None:
            dfs["sample"] = hits.evaluate(
                compiled, "sample", additional_cols=[TIER_COLUMN]
            )
        genome = hits.evaluate(
            compiled, "genome", additional_cols=["long_name", TIER_COLUMN]
        )
        if tax_df is not None:
            joined = {
                k: tax_df.join(df, on="genome", how="left") for k, df in genome.items()
            }
            genome = replace(genome, groups=joined)
        dfs["genome"] = genome
        results[output_dir] = {
            "dfs": dfs,
            "meta": meta,
            "taxanomy_tree_data": tax_tree_data,
            "title": title(rules_tsv),
        }
    return results


def save_visualized(
    out: Path,
    sheets: dict[Path, tuple[Path, CompiledRules]],
    results: dict[Path, dict],
    save_needed_features: bool,
) -> None:
    """Write each sheet's tables (and Gene IDs) to out/SUMMARIZE/<folder> and
    its heatmaps to out/VISUALIZE/<folder>."""
    for folder, (rules_tsv, compiled) in sheets.items():
        result = results[folder]
        if not result["dfs"]["genome"]:
            logger.warning(f"{rules_tsv}: include_when left out every rule; skipped")
            continue
        tables, maps = out / SUMMARIZE_DIR / folder, out / VISUALIZE_DIR / folder
        tables.mkdir(parents=True, exist_ok=True)
        maps.mkdir(parents=True, exist_ok=True)
        write_tables(result["dfs"], tables)
        if save_needed_features:
            (tables / "needed_features.txt").write_text(
                "\n".join(compiled.needed_features_raw)
            )
        write_heatmaps(result["dfs"], result["meta"], maps, result["title"])
        logger.info(f"Visualized {rules_tsv} in {tables} and {maps}")


def serve(out: Path, results: dict[Path, dict], port: int, save: bool) -> None:
    """Serve the live dashboard of the (one) sheet; each browser session gets
    its own Dashboard, saving downloads to out/VISUALIZE/<folder> if `save`."""
    [(folder, args)] = results.items()
    output_dir = out / VISUALIZE_DIR / folder if save else None
    pn.serve(lambda: Dashboard(**args, output_dir=output_dir), port=port)


def write_tables(dfs: dict[str, RuleResults], output_dir: Path) -> None:
    """Per Evaluation Level, the vertical table and the wide ones: one row per
    rule, one column per genome or sample, of Presence or Coverage and, with
    abundances, of abundance in its own table. For rules that list their genes,
    such as `cluster`'s, also a table of one row per rule and gene."""
    for level, results in dfs.items():
        df = pl.concat(results.values(), how="diagonal_relaxed")
        df.select([level, pl.all().exclude(level)]).write_csv(
            output_dir / f"df_vertical_{level}.tsv", separator="\t"
        )
        rule = list(results.rule_cols)
        values = list(dict.fromkeys(results.value_cols.values()))
        df.pivot(on=level, index=rule, values=values).write_csv(
            output_dir / f"df_{level}.tsv", separator="\t"
        )
        if results.abundance:
            df.pivot(on=level, index=rule, values=results.abundance).write_csv(
                output_dir / f"df_{level}_abundance.tsv", separator="\t"
            )
        if results.genes is not None:
            results.genes.write_csv(
                output_dir / f"df_{level}_genes.tsv", separator="\t"
            )


def title(rules_tsv: Path) -> str:
    """The heatmap title, from the sheet's file name: gut.tsv or rules_gut.tsv is GUT."""
    rule_type = (
        Path(rules_tsv)
        .stem.lower()
        .removeprefix("rule_")
        .removeprefix("rules_")
        .removeprefix("distill_")
        .removesuffix("_rules")
        .removesuffix("_rule")
    ).upper()
    return f"DRAM {rule_type} VISUALIZATION"
