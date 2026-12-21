import subprocess
import sys

import numpy as np
import polars as pl
import pytest

from dram_rules import rules_api
from dram_rules.rule_parser import functions


@pytest.mark.parametrize(
    "first", ["dram_rules.rules_api", "dram_rules.rule_parser.functions"]
)
def test_registered_builtins_are_public_in_either_import_order(first):
    subprocess.run(
        [
            sys.executable,
            "-c",
            f"""
import sys
import {first}
from dram_rules import rules_api as api
from dram_rules.rules_api import cluster, Rows, GeneSetGenes, parse_ids

assert "panel" not in sys.modules
assert "cluster" in api.default_functions
for entry in api.default_functions:
    assert entry.name in api.__all__
    assert getattr(api, entry.name) is entry.fn
""",
        ],
        check=True,
    )


def test_direct_call_matches_rule_sheet(tmp_path, evaluate_annotations):
    assert functions.at_least is rules_api.at_least
    sheet = tmp_path / "rules.tsv"
    sheet.write_text("name\trule\nBoth\tat_least(2, (A, B))\n")
    rows = pl.DataFrame(
        {
            "query_id": ["a1", "b1", "a2"],
            "input_fasta": ["g1", "g1", "g2"],
            "kegg_id": ["A", "B", "A"],
        }
    )
    result = evaluate_annotations(sheet, rows)["grp"].sort("genome")
    genes = rules_api.GeneSet(np.array([[1, 1], [1, 0]]), ("A", "B"))
    assert (
        rules_api.at_least(2, genes).tolist()
        == result["present"].to_list()
        == [True, False]
    )


def test_custom_file_does_not_change_public_functions(tmp_path):
    path = tmp_path / "custom.py"
    path.write_text(
        "from dram_rules.rules_api import GeneSet, PerSample, rule_function\n"
        "@rule_function\n"
        "def both(genes: GeneSet) -> PerSample:\n"
        "    return genes.present.all(axis=1)\n"
    )
    before = list(rules_api.__all__)
    assert "both" in rules_api.default_functions.with_files([path])
    assert "both" not in rules_api.default_functions
    assert rules_api.__all__ == before
    assert not hasattr(rules_api, "both")
