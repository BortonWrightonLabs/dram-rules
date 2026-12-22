"""The public ID parsing API: what a DRAM Hook imports to read the Gene IDs
dram-rules would."""

import polars as pl
import pytest

from dram_rules.rules_api import (
    ID_PARSERS,
    find_all,
    id_columns,
    match_key,
    parse_ids,
    split_on,
)


@pytest.mark.parametrize("cell", [None, ""])
@pytest.mark.parametrize("column", [*ID_PARSERS, "x_acc", "x_EC", "x"])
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
    columns = [
        "query_id",
        "scaffold",
        "contig",
        "scaffold_length",
        "kegg_id",
        "mydb_id",
        "rank",
        "sample:s1",
        "",
    ]
    assert id_columns(columns) == ["kegg_id", "mydb_id"]


def first_field(col):
    """A user's own parser: "acc1|desc" -> ["acc1"]."""
    return pl.concat_list(pl.col(col).str.split("|").list.first())


@pytest.mark.parametrize(
    "parser, cell, expected",
    [
        (split_on(";"), "VOG1; VOG2;", ["VOG1", "VOG2"]),
        (find_all(r"MY\d+"), "MY1 (MY22)", ["MY1", "MY22"]),
        (first_field, "acc1|a protein", ["acc1"]),
        (split_on(";"), None, []),
        (find_all(r"MY\d+"), None, []),
        (first_field, None, []),
    ],
)
def test_parse_ids_reads_a_column_with_a_given_parser(parser, cell, expected):
    annotations = pl.DataFrame({"mydb_id": [cell]}, schema={"mydb_id": pl.String})
    ids = annotations.select(parse_ids("mydb_id", parser)).to_series().to_list()
    assert ids == [expected]
