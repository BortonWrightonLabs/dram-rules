import polars as pl
import pytest

from dram_rules.rules_api import CompiledRules, Hits, RuleError


def compile_filter(expression, **options):
    rules = pl.DataFrame(
        {
            "name": [None, None, "matches"],
            "alias": ["eligible", "accepted", None],
            "rule": [expression, "@eligible", "@accepted -> count_rows(>=, 1)"],
            "group": [None, None, "g"],
        }
    )
    return CompiledRules.from_rules(rules=rules, **options)


@pytest.mark.parametrize(
    "cutoff,expected",
    [(2, [True, False, False, False]), (4, [True, False, True, False])],
)
def test_alias_edits_change_the_mask_and_the_rule_together(cutoff, expected):
    rows = pl.DataFrame(
        {
            "input_fasta": ["a", "b", "c", "d"],
            "query_id": ["a1", "b1", "c1", "d1"],
            "status": [None, "XX", "ok", "ok"],
            "score": [1, 1, 3, None],
        }
    )
    sheet = compile_filter(
        'not(filter_contains(status, "^X", regex=true))'
        f" & filter_compare(score, <=, {cutoff})"
    )
    selected = sheet.row_filter("accepted")
    assert rows.with_columns(keep=selected)["keep"].to_list() == expected
    assert rows.filter(selected)["input_fasta"].to_list() == [
        name for name, keep in zip(rows["input_fasta"], expected) if keep
    ]
    result = Hits.load(rows, [sheet]).evaluate(sheet, "genome")
    assert result["g"].sort("genome")["present"].to_list() == expected


def test_filter_only_sheet_and_invalid_aliases():
    sheet = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {
                "name": [None, None],
                "alias": ["positive", "other"],
                "rule": ["filter_compare(score, >, 0)", "A | B"],
                "group": [None, None],
            }
        )
    )
    assert isinstance(sheet.row_filter("positive"), pl.Expr)
    with pytest.raises(RuleError, match="Undefined alias: @missing"):
        sheet.row_filter("missing")
    with pytest.raises(RuleError, match="@other.*not a row filter"):
        sheet.row_filter("other")


def test_custom_filter_and_missing_column_handling(tmp_path):
    functions = tmp_path / "filters.py"
    functions.write_text(
        "import polars as pl\n"
        "from dram_rules.rules_api import Column, RowFilter, rule_function\n"
        "@rule_function(needs_columns=('active',))\n"
        "def filter_active(col: Column) -> RowFilter:\n"
        "    return pl.col('active') & pl.col(col)\n"
    )
    sheet = compile_filter(
        'not(filter_active(skip)) | filter_contains(state, "ok")',
        function_files=[functions],
    )
    rows = pl.DataFrame({"state": ["bad", "ok"], "skip": [False, True]})
    selected = sheet.row_filter("accepted", columns=rows.columns)
    assert rows.filter(selected)["state"].to_list() == ["ok"]
    complete = rows.with_columns(active=True)
    assert complete.filter(sheet.row_filter("accepted")).height == 2
    with pytest.raises(RuleError, match="@accepted.*active.*state"):
        sheet.row_filter("accepted", columns=["skip"])


def test_missing_column_under_negation_is_never_a_match(caplog):
    sheet = compile_filter('not(filter_contains(absent, "x"))')
    rows = pl.DataFrame({"input_fasta": ["g"], "query_id": ["q"]})
    with pytest.raises(RuleError, match="absent"):
        sheet.row_filter("eligible", columns=rows.columns)
    with pytest.raises(pl.exceptions.ColumnNotFoundError):
        rows.filter(sheet.row_filter("eligible"))
    result = Hits.load(rows, [sheet]).evaluate(sheet, "genome")
    assert not result and "absent" in caplog.text


def test_filter_needing_evaluated_arguments_cannot_run_standalone(tmp_path):
    functions = tmp_path / "filters.py"
    functions.write_text(
        "import polars as pl\n"
        "from dram_rules.rules_api import PerSample, RowFilter, rule_function\n"
        "@rule_function\n"
        "def filter_found(found: PerSample) -> RowFilter:\n"
        "    return pl.lit(found.any())\n"
    )
    sheet = compile_filter("filter_found(A)", function_files=[functions])
    with pytest.raises(RuleError, match="@eligible.*filter_found"):
        sheet.row_filter("eligible")


def test_declared_only_column_must_be_checked_before_negation(tmp_path):
    functions = tmp_path / "filters.py"
    functions.write_text(
        "import polars as pl\n"
        "from dram_rules.rules_api import Column, RowFilter, rule_function\n"
        "@rule_function(needs_columns=('active',))\n"
        "def filter_skip(col: Column) -> RowFilter:\n"
        "    return pl.col(col)\n"
    )
    sheet = compile_filter("not(filter_skip(skip))", function_files=[functions])
    rows = pl.DataFrame({"skip": [False]})
    with pytest.raises(RuleError, match="columns.*active"):
        sheet.row_filter("eligible")
    with pytest.raises(RuleError, match="active"):
        sheet.row_filter("eligible", columns=rows.columns)
    complete = rows.with_columns(active=True)
    assert (
        complete.filter(sheet.row_filter("eligible", columns=complete.columns)).height
        == 1
    )
