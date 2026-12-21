import doctest
import subprocess
import sys
from pathlib import Path

import polars as pl
import pytest

from dram_rules.rules_api import CompiledRules, RuleError


def test_python_api_examples():
    guide = Path(__file__).resolve().parents[1] / "docs/python_api.md"
    result = doctest.testfile(str(guide), module_relative=False)
    assert result.attempted and not result.failed


def test_compile_without_refinement_imports(tmp_path):
    path = tmp_path / "rules.tsv"
    path.write_text("name\trule\tgroup\nexample\t@Acetate-6\tg\n")
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from typing import get_type_hints
from dram_rules.rules_api import CompiledRules

assert get_type_hints(CompiledRules)
assert "dram_rules.rule_parser.rules" not in sys.modules

sheet = CompiledRules.from_rules(sys.argv[1])
assert sheet.needed_features_raw == {"K00156"}
assert "panel" not in sys.modules
assert "xlsxwriter" not in sys.modules
""",
            str(path),
        ],
        check=True,
    )


def test_compiled_ids_with_custom_columns_aliases_and_functions(tmp_path):
    functions = tmp_path / "functions.py"
    functions.write_text(
        "from dram_rules.rules_api import GeneSet, PerSample, rule_function\n"
        "@rule_function\n"
        "def any_part(genes: GeneSet) -> PerSample:\n"
        "    return genes.present.any(axis=1)\n"
    )
    rules = pl.DataFrame(
        {
            "title": [None, "one", "two"],
            "shortcut": ["pair", None, None],
            "rule": [
                "my_id@Abc | xyz",
                "any_part(@pair)",
                'filter_contains(desc, "abc") -> count_rows(>=, 1)',
            ],
            "section": [None, "g", "g"],
        }
    )
    path = tmp_path / "sheet.tsv"
    rules.write_csv(path, separator="\t")
    options = {
        "label_col": "title",
        "alias_col": "shortcut",
        "group_col": "section",
        "function_files": [functions],
    }
    for source in ({"rules_path": path}, {"rules": rules}, {"rules": rules.lazy()}):
        sheet = CompiledRules.from_rules(**source, **options)
        assert sheet.needed_features_raw == {"my_id@Abc", "xyz"}
        assert sheet.needed_features == {"MY_ID@ABC", "XYZ"}
        assert sheet.features_by_rules == {"one": {"my_id@Abc", "xyz"}, "two": set()}


def test_replace_or_disable_common_aliases(tmp_path):
    common = tmp_path / "aliases.tsv"
    common.write_text("name\talias\trule\n\tcustom\txyz\n")
    rules = pl.DataFrame({"name": ["one"], "rule": ["@custom"], "group": ["g"]})
    sheet = CompiledRules.from_rules(rules=rules, common_rules_path=common)
    assert sheet.needed_features_raw == {"xyz"}
    aliases = pl.scan_csv(common, separator="\t")
    assert CompiledRules.from_rules(
        rules=rules, common_rules=aliases
    ).needed_features_raw == {"xyz"}
    with pytest.raises(RuleError, match="Undefined alias: @Acetate-6"):
        CompiledRules.from_rules(
            rules=rules.with_columns(rule=pl.lit("@Acetate-6")), common_rules_path=None
        )


def test_missing_sheet_is_a_rule_error():
    with pytest.raises(RuleError, match="exactly one"):
        CompiledRules.from_rules()


def test_alias_without_an_expression_names_the_alias():
    rules = pl.DataFrame(
        {"name": [None], "alias": ["blank"], "rule": ["  "], "group": [None]}
    )
    with pytest.raises(RuleError, match="@blank.*expression"):
        CompiledRules.from_rules(rules=rules)


@pytest.mark.parametrize("options", ["null", "[]", 5])
def test_invalid_rule_options_name_the_rule(options):
    rules = pl.DataFrame(
        {"name": ["example"], "group": ["g"], "rule_options": [options]}
    )
    with pytest.raises(RuleError, match="rule_options.*example"):
        CompiledRules.from_rules(rules=rules)
