import polars as pl
import pytest

from dram_rules.heatmaps import PRESENCE, View, heatmaps
from dram_rules.rule_parser.rules import RuleResults

LINEAGE = "d__Bacteria;p__A;c__A;o__A;f__A;g__Gen;s__one"
GROUP = pl.DataFrame(
    {
        "genome": ["b", "a", "a", None],
        "taxonomy": [LINEAGE, None, None, LINEAGE],
        "label": ["r1", "r1", "r2", "r1"],
        "coverage_percentage": [0.1, 0.5, None, 1.0],
        "mean_sample_abundance": [0.0, 0.0, 0.0, 0.0],
    }
)
META = pl.DataFrame({"genome": ["a"], "name": ["Completeness"], "value": [90.0]})


def maps(view: View, meta=META):
    dfs = {
        "genome": RuleResults(
            {"G1": GROUP, "G2": GROUP},
            "label",
            ("label",),
            {"G1": "coverage_percentage", "G2": "coverage_percentage"},
            "mean_sample_abundance",
        )
    }
    return heatmaps(dfs, meta, view)


def test_meta_comes_first_with_its_own_columns():
    first, group, _ = maps(View("genome"))
    assert (first.title, first.x, first.color) == ("Meta", "name", "value")
    assert (group.title, group.x, group.color) == ("G1", "label", "coverage_percentage")


def test_meta_is_left_out_when_colouring_by_abundance():
    out = maps(View("genome", "mean_sample_abundance"))
    assert [h.title for h in out] == ["G1", "G2"]
    assert out[0].c_max == 1  # every abundance is 0
    assert out[0].tooltips == GROUP.columns


def test_rows_sort_by_level_keeping_ties_in_order_and_nulls_last():
    group = maps(View("genome"))[1]
    assert group.df["genome"].to_list() == ["a", "a", "b", None]
    assert group.df["label"].to_list() == ["r1", "r2", "r1", "r1"]


def test_min_coverage_draws_lower_coverage_as_zero():
    group = maps(View("genome", PRESENCE, min_coverage=0.5))[1]
    assert group.df["coverage_percentage"].to_list() == [0.5, None, 0.0, 1.0]
    assert GROUP["coverage_percentage"].to_list() == [0.1, 0.5, None, 1.0]


def test_taxa_filter_keeps_genomes_without_a_taxonomy():
    group = maps(View("genome", taxa=[]), meta=None)[0]
    assert group.df["genome"].to_list() == ["a", "a"]
    selected = maps(View("genome", taxa=[LINEAGE]), meta=None)[0]
    assert selected.df["genome"].to_list() == ["a", "a", "b", None]


def test_no_genome_left_means_no_heatmaps():
    empty = GROUP.filter(pl.col("taxonomy").is_not_null())
    dfs = {"genome": RuleResults({"G1": empty}, "label", ("label",), {"G1": "present"})}
    assert heatmaps(dfs, None, View("genome", taxa=[])) == []


@pytest.mark.parametrize(
    ("rank", "label"), [("genus", "g__Gen | b"), ("class", "c__A | b")]
)
def test_taxonomy_labels_only_the_first_heatmap(rank, label):
    first, second = maps(View("genome", taxonomy_rank=rank), meta=None)
    assert first.y == "taxonomy_label" and second.y == "genome"
    assert first.df["taxonomy_label"].to_list() == ["a", "a", label, None]
