"""The public ID parsing API: what a DRAM Hook imports to read the Gene IDs
dram-rules would."""

import polars as pl
import pytest

from dram_rules.rules_api import id_columns, match_key, parse_ids


@pytest.mark.parametrize(
    "column, cell, expected",
    [
        ("dbcan_id", "GH31_1", ["GH31_1", "GH31"]),
        ("kegg_id", "K00001/K00002", ["K00001", "K00002"]),
        ("ko_id", "K00001,", ["K00001"]),
        ("pfam_hits", "Pkinase [PF00069.28]", ["PF00069"]),
        ("kegg_EC", "EC:1.1.1.1; EC:3.1.1.6", ["EC:1.1.1.1", "EC:3.1.1.6"]),
    ],
)
def test_parse_ids_reads_a_cell(column, cell, expected):
    annotations = pl.DataFrame({column: [cell]})
    assert annotations.select(parse_ids(column)).item().to_list() == expected


@pytest.mark.parametrize("cell", [None, ""])
@pytest.mark.parametrize(
    # One column per kind of parser: whole cell, split, regex, suffix, unknown.
    "column",
    ["camper_id", "kegg_id", "dbcan_id", "tcdb_id", "pfam_id", "x_acc", "x_EC", "x"],
)
def test_parse_ids_gives_an_empty_list_for_an_empty_cell(column, cell):
    annotations = pl.DataFrame({column: [cell]}, schema={column: pl.String})
    assert annotations.select(parse_ids(column)).to_series().to_list() == [[]]


@pytest.mark.parametrize(
    "annotation_id, rule_id",
    [
        ("1.3.1.57", "EC:1.3.1.57"),
        ("ec:1.3.1.57", "1.3.1.57"),
        ("GH107;3.2.1.212", "GH107;EC:3.2.1.212"),
        ("mtrA", "MtrA"),
    ],
)
def test_match_key_is_the_same_for_ids_that_match(annotation_id, rule_id):
    keys = pl.DataFrame({"id": [annotation_id, rule_id]}).select(
        match_key(pl.col("id"))
    )
    assert keys["id"].n_unique() == 1


def test_match_key_differs_for_ids_that_do_not_match():
    keys = pl.DataFrame({"id": ["GH5", "GH51"]}).select(match_key(pl.col("id")))
    assert keys["id"].n_unique() == 2


def test_id_columns_are_the_columns_searched_for_gene_ids():
    columns = ["query_id", "scaffold", "kegg_id", "mydb_id", "rank", "sample:s1", ""]
    assert id_columns(columns) == ["kegg_id", "mydb_id"]
