import re
from pathlib import Path

import polars as pl
import pytest

from dram_rules.cli import COMMON_RULES, ECOSYSTEMS, TRAITS_SHEET, VISUALIZE_ONLY_ECOS
from dram_rules.make_summarize import SUMMARIZE_SHEETS_DIR, TOPICS, load_rule_sheet
from dram_rules.rule_parser.rules import (
    CompiledRules,
    Name,
    RuleError,
    load_rules,
    prepare_present_map_df,
)
from dram_rules.rules_api import ID_PARSERS, parse_ids

DATA_DIR = Path(__file__).parent / "data"

BASIC_NEEDS = {
    "K00399",
    "K00400",
    "K00401",
    "K00402",
    "K03421",
    "K03422",
    "K02591",
    "K02586",
    "K02588",
}

COMPOUND_NEEDS = {
    "K00400",
    "K00399",
    "K03422",
    "K02591",
    "K13380",
    "K02588",
    "K00401",
    "K00402",
    "K00333",
    "K03421",
    "K02586",
    "K14126",
}

# What each rule in the test sheets means with its aliases written out in full.
NOT_B4 = "not((K02591 | K02586 | K02588))"
BASIC_EXPANDED = {
    "A": f"(K00399 | K00400 | K00401 | K00402 | K03421 | K03422) & {NOT_B4}",
}

COMPOUND_EXPANDED = {
    "A": BASIC_EXPANDED["A"],
    "B": "percent(50, (K00399, (K00401 & K00402 & (K00333 | K03421) & (K03422 | K13380)),"
    " K00400, K00401, K00402, K03421, K03422)) | (K02591 | K02586 | K02588)",
    "C": 'not(filter_contains(kegg_description, "nitrate reductase"))'
    " -> filter_compare(heme_regulatory_motif_count, >=, 2) -> count_rows(>=, 2)",
    "D": "percent(50, (K00399, K14126, K02588))",
}


def compile_text(rule: str):
    """Compile one rule written without aliases."""
    return CompiledRules.from_rules(
        rules=pl.DataFrame({"name": ["r"], "rule": [rule], "group": ["g"]}).lazy()
    ).rules["r"]


def test_dbcan_sub_ec_parsing():
    annotations = pl.DataFrame(
        {
            "dbcan_sub_ec": [
                "2.4.1.25:4;3.2.1.68:75;3.2.1.-:1",
                "1.2.3.4:2",
            ]
        }
    )

    parsed = annotations.select(parse_ids("dbcan_sub_ec")).to_series().to_list()

    # Parsers only find the ids; the "EC:" prefix is normalized at match time.
    assert parsed == [
        ["2.4.1.25", "3.2.1.68", "3.2.1.-"],
        ["1.2.3.4"],
    ]


@pytest.mark.parametrize(
    "column, annotation, expected",
    [
        # Versioned Pfam ids lose their version; several hits per cell.
        (
            "pfam_hits",
            "Pkinase [PF00069.28]; PK_Tyr [PF07714.20]",
            ["PF00069", "PF07714"],
        ),
        ("pfam_id", "PF00001.23", ["PF00001"]),
        ("kegg_id", "K00001/K00002", ["K00001", "K00002"]),
        # A trailing separator doesn't give an empty id.
        ("ko_id", "K00001,", ["K00001"]),
        # CAZy ECs written either "(EC x)" or "EC:x".
        (
            "cazy_hits",
            "GH5 (EC 3.2.1.4); GH9 (EC 3.2.1.-)",
            ["EC:3.2.1.4", "EC:3.2.1.-"],
        ),
        ("cazy_hits", "GH5 [EC:3.2.1.4]", ["EC:3.2.1.4"]),
        ("methyl_id", "M1 some desc, M2 other", ["M1", "M2"]),
        # CARD MMseqs2 hits: the ARO number inside the description.
        (
            "card_description",
            "gb|AAF86697.1|ARO:3001817|ACC-3 [Hafnia alvei] Partial",
            ["3001817"],
        ),
        # RGI's several values per cell, from a real RGI output.
        (
            "rgi_amr_gene_family",
            "glycopeptide resistance gene cluster; vanT",
            ["glycopeptide resistance gene cluster", "vanT"],
        ),
        (
            "rgi_drug_class",
            "fluoroquinolone antibiotic; tetracycline antibiotic",
            ["fluoroquinolone antibiotic", "tetracycline antibiotic"],
        ),
        ("rgi_aro", "3000777", ["3000777"]),
        # Split ids lose the spaces DRAM writes after separators.
        ("peptidase_family", "M1; M2", ["M1", "M2"]),
        # Whole EC numbers only, from DRAM1's "_or_"-joined cells.
        (
            "cazy_subfam_ec",
            "3.2.1.17,3.2.1.17_or_4.2.2.n1",
            ["3.2.1.17", "3.2.1.17", "4.2.2.n1"],
        ),
        # A subfamily or model variant also counts for its CAZy family.
        ("dbcan_id", "GH13_26", ["GH13_26", "GH13"]),
        ("dbcan_id", "GT2_Glycos_transf_2", ["GT2_Glycos_transf_2", "GT2"]),
        ("dbcan_id", "GH5", ["GH5"]),
        ("dbcan_id", "GH13; GH13_26", ["GH13", "GH13_26"]),
        # A TCDB hit, its TC number, and the TC number's subfamily and family.
        (
            "tcdb_id",
            "2.A.7.1.6-O31792",
            ["2.A.7.1.6-O31792", "2.A.7.1.6", "2.A.7.1", "2.A.7"],
        ),
        (
            "tcdb_id",
            "3.A.1.32.4-WP_109207852",
            ["3.A.1.32.4-WP_109207852", "3.A.1.32.4", "3.A.1.32", "3.A.1"],
        ),
        # Every *_EC column holds EC numbers, listed in ID_PARSERS or not.
        ("dbcan_EC", "EC:3.1.1.6; EC:3.1.1.72", ["EC:3.1.1.6", "EC:3.1.1.72"]),
        ("foo_EC", "EC:2.4.1.-; EC:3.1.1.6", ["EC:2.4.1.-", "EC:3.1.1.6"]),
        ("kegg_EC", "EC:1.1.1.1 EC:4.2.2.n1", ["EC:1.1.1.1", "EC:4.2.2.n1"]),
        ("unknown_db_id", "abc123", ["abc123"]),
        ("unknown_db_acc", "XYZ0001.4", ["XYZ0001"]),
    ],
)
def test_parse_ids(column, annotation, expected):
    annotations = pl.DataFrame({column: [annotation]})
    assert annotations.select(parse_ids(column)).item().to_list() == expected


@pytest.mark.parametrize(
    "column, annotation, feature",
    [
        ("pfam_hits", "Pkinase [PF00069.28]", "PF00069"),
        ("cazy_hits", "GH5 (EC 3.2.1.4)", "EC:3.2.1.4"),
        ("cazy_hits", "GH5 (EC 3.2.1.4)", "3.2.1.4"),
    ],
)
def test_known_formats_match_rule_ids(column, annotation, feature):
    annotations = pl.DataFrame({"query_id": ["gene1"], column: [annotation]})

    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={feature},
    )

    assert parsed.rows() == [("gene1", feature)]


@pytest.mark.parametrize(
    "column, annotation, feature",
    [
        ("custom_ec", "3.2.1.212", "EC:3.2.1.212"),
        ("custom_ec", "EC:3.2.1.212", "3.2.1.212"),
        ("custom_ec", "ec:3.2.1.-", "EC:3.2.1.-"),
        ("custom_ec", "GH107;3.2.1.212", "GH107;EC:3.2.1.212"),
        ("dbcan_sub_ec", "3.2.1.212:4", "EC:3.2.1.212"),
        ("dbcan_sub_ec", "3.2.1.212:4", "3.2.1.212"),
    ],
)
def test_ec_prefix_fallback(column, annotation, feature):
    annotations = pl.DataFrame({"query_id": ["gene1"], column: [annotation]})

    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={feature},
    )

    assert parsed.rows() == [("gene1", feature)]
    assert annotations[column][0] == annotation


def test_dbcan_subfamily_matches_family_ec_rule():
    annotations = pl.DataFrame(
        {
            "query_id": ["gene1"],
            "dbcan_id": ["GH13_26"],
            "dbcan_sub_ec": ["3.2.1.68:75"],
        }
    )
    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={"GH13;EC:3.2.1.68", "GH13_26;EC:3.2.1.68"},
    )
    assert set(parsed.rows()) == {
        ("gene1", "GH13;EC:3.2.1.68"),
        ("gene1", "GH13_26;EC:3.2.1.68"),
    }


@pytest.mark.parametrize(
    "rule_id, matches",
    [
        ("2.A.7.1", True),
        ("2.A.7.1.6", True),
        ("2.A.7.1.6-O31792", True),
        ("2.A.7.1.5", False),
        ("2.A", False),
    ],
)
def test_tcdb_rule_ids_match_hit_and_parents(rule_id, matches):
    annotations = pl.DataFrame({"query_id": ["gene1"], "tcdb_id": ["2.A.7.1.6-O31792"]})
    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={rule_id},
    )
    assert (parsed.height == 1) is matches


def built_in_gene_ids():
    """(sheet name, Gene ID as written) for every built-in sheet, Common Alias Sheet included."""
    sheets = [
        *ECOSYSTEMS.values(),
        *VISUALIZE_ONLY_ECOS.values(),
        TRAITS_SHEET,
        *(SUMMARIZE_SHEETS_DIR / name for name in TOPICS.values()),
    ]
    return {
        (sheet.name, gene_id)
        for sheet in sheets
        for gene_id in load_rule_sheet(sheet, COMMON_RULES, ()).needed_features_raw
    }


def test_built_in_tcdb_ids_are_written_as_dram_writes_them():
    # DRAM writes "<TC number>-<accession>"; "2.A.6.2.7_P24177" never matched.
    tcdb_shaped = re.compile(r"^\d+\.[A-Z]\.\d+")
    valid = re.compile(r"^\d+\.[A-Z]\.\d+(\.\d+)*(-\S+)?$")
    bad = {
        (sheet, gene_id)
        for sheet, gene_id in built_in_gene_ids()
        if tcdb_shaped.match(gene_id) and not valid.match(gene_id)
    }
    assert not bad


def test_built_in_kos_are_upper_case():
    # Matching ignores case, but summaries keep the Gene ID as written, so "k08094" and "K08094" become two rows.
    bad = {
        (sheet, gene_id)
        for sheet, gene_id in built_in_gene_ids()
        if re.fullmatch(r"k\d{5}", gene_id)
    }
    assert not bad


def test_dbcan_compound_ec_fallback():
    annotations = pl.DataFrame(
        {
            "query_id": ["gene1", "gene2", "gene3", "gene4"],
            "dbcan_id": ["GH107", "GH168", "GH107", "GH107"],
            "dbcan_sub_ec": ["3.2.1.212:4", "3.2.1.-:1", "-", None],
            "custom_ec": ["EC:3.2.1.212", None, None, None],
        }
    )

    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={
            "GH107;EC:3.2.1.212",
            "GH107;3.2.1.212",
            "GH168;EC:3.2.1.-",
            "EC:3.2.1.212",
            "3.2.1.212",
        },
    )

    assert set(parsed.iter_rows()) == {
        ("gene1", "GH107;EC:3.2.1.212"),
        ("gene1", "GH107;3.2.1.212"),
        ("gene2", "GH168;EC:3.2.1.-"),
        ("gene1", "EC:3.2.1.212"),
        ("gene1", "3.2.1.212"),
    }
    assert parsed.height == 5


def test_ec_prefix_fallback_preserves_other_identifiers():
    annotations = pl.DataFrame(
        {
            "query_id": ["gene1", "gene2", "gene3"],
            "custom_id": ["SPEC:123", "K00001", None],
        }
    )

    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={"SPEC:123", "SP123", "K00001"},
    )

    assert set(parsed.iter_rows()) == {("gene1", "SPEC:123"), ("gene2", "K00001")}


def test_custom_accession_columns():
    annotations = pl.DataFrame(
        {
            "query_id": ["gene1", "gene2", "gene3", "gene4", "gene5"],
            "custom_hmm_acc": [
                "PF00001.23",
                "PF00002",
                "custom.domain.12",
                "custom.domain",
                None,
            ],
            "custom_id": ["ID.2", None, None, None, None],
        }
    )

    parsed = prepare_present_map_df(
        annotations,
        count_col="query_id",
        besthit_cols=list(ID_PARSERS),
        needed_features={"PF00001", "PF00002", "CUSTOM.DOMAIN", "ID.2"},
    )

    assert set(parsed.iter_rows()) == {
        ("gene1", "PF00001"),
        ("gene1", "ID.2"),
        ("gene2", "PF00002"),
        ("gene3", "CUSTOM.DOMAIN"),
        ("gene4", "CUSTOM.DOMAIN"),
    }
    assert annotations["custom_hmm_acc"][0] == "PF00001.23"


@pytest.mark.parametrize(
    "rule",
    [
        "at_least(2, [K1, K2, K3])",
        "[K1 | K2] & K3",
        "kegg_id@[K1, K2]",
        "K1 & [K2 | K3]",
        "(K1 | K2]",
        "A | B & [C | D]",  # also ambiguous, which the parser meets first
    ],
)
def test_square_brackets_are_rejected_naming_parentheses(rule):
    with pytest.raises(RuleError, match=r"Use parentheses `\(\.\.\.\)`") as error:
        compile_text(rule)
    assert rule in str(error.value)


def test_an_alias_can_hold_a_gene_set():
    compiled = CompiledRules.from_rules(
        common_rules_path=None,
        rules=pl.DataFrame(
            {
                "name": ["written out", "by alias", ""],
                "alias": ["", "", "CalvinCycle"],
                "rule": [
                    "percent(50, (K1, (K2 | K3)))",
                    "percent(50, @CalvinCycle)",
                    "(K1, (K2 | K3))",
                ],
                "group": ["g", "g", None],
            }
        ).lazy(),
    )
    assert str(compiled.rules["written out"]) == str(compiled.rules["by alias"])
    assert compiled.features_by_rules["by alias"] == {"K1", "K2", "K3"}


def test_square_brackets_in_quoted_text_are_allowed():
    rule = 'filter_contains(kegg_description, "[EC:1.8.98.6]") -> count_rows(>=, 1)'
    compile_text(rule)


@pytest.mark.parametrize("rule", ["(K12345", "K12345)", "at_least(1, (K1, K2)"])
def test_mismatched_parentheses(rule):
    with pytest.raises(RuleError, match="mismatched parentheses"):
        compile_text(rule)


def test_parentheses_in_quoted_text_are_not_mismatched():
    with pytest.raises(RuleError, match="ambiguous use"):
        compile_text('tax("a (b") & A | B')


def test_alias_only_rules_preserve_nulls():
    definitions, rules, frame = load_rules(
        rules=pl.DataFrame(
            {
                "name": [None],
                "alias": ["Example"],
                "rule": ["K12345"],
                "description": [None],
            }
        ).lazy()
    )

    assert definitions == {"Example": Name("K12345")}
    assert rules == {}
    assert frame.row(0, named=True)["description"] is None


def test_rules_with_all_null_aliases():
    definitions, rules, _ = load_rules(
        rules=pl.DataFrame(
            {"name": ["Example"], "alias": [None], "rule": ["K12345"]}
        ).lazy()
    )

    assert definitions == {}
    assert rules == {"Example": Name("K12345")}


def test_backup_group_col_fills_nulls_without_mutating_defaults():
    from dram_rules.definitions import BACKUP_GROUPBY_COLUMNS

    before = list(BACKUP_GROUPBY_COLUMNS)
    rules = pl.DataFrame(
        {
            "name": ["A", "B"],
            "rule": ["K1", "K2"],
            "topic_ecosystem": ["eco", None],
            "module": ["mod_a", "mod_b"],
        }
    ).lazy()

    for _ in range(2):
        compiled = CompiledRules.from_rules(rules=rules, common_rules_path=None)
        # topic_ecosystem is the group col; its null is filled from module.
        assert compiled.df["topic_ecosystem"].to_list() == ["eco", "mod_b"]
    assert BACKUP_GROUPBY_COLUMNS == before


def test_basic_compiled_rules():
    compiled = CompiledRules.from_rules(rules_path=DATA_DIR / "basic_rules.tsv")
    assert compiled.needed_features == BASIC_NEEDS

    assert compiled.rules == {k: compile_text(v) for k, v in BASIC_EXPANDED.items()}


def presence_table(dfs: dict) -> pl.DataFrame:
    """One row per genome, one True/False column per rule."""
    return (
        dfs["grp"]
        .pivot(on="name", index="genome", values="present")
        .rename({"genome": "input_fasta"})
    )


def test_basic_rules_pass_annotation(evaluate_annotations):
    df = presence_table(
        evaluate_annotations(
            DATA_DIR / "basic_rules.tsv",
            pl.read_csv(DATA_DIR / "basic_anno.tsv", separator="\t"),
        )
    )

    true_df = pl.DataFrame(
        {
            "input_fasta": ["bin1", "bin2", "bin3", "bin4", "bin5", "bin6"],
            "A": [True, False, False, False, False, False],
        }
    )
    assert df.equals(true_df)


def test_compoun_compiled_rules():
    compiled = CompiledRules.from_rules(rules_path=DATA_DIR / "compound_rules.tsv")
    assert compiled.needed_features == COMPOUND_NEEDS

    assert compiled.rules == {k: compile_text(v) for k, v in COMPOUND_EXPANDED.items()}


def test_compound_rules_pass_annotation(evaluate_annotations):
    df = presence_table(
        evaluate_annotations(
            DATA_DIR / "compound_rules.tsv",
            pl.read_csv(DATA_DIR / "basic_anno.tsv", separator="\t"),
        )
    )

    true_df = pl.DataFrame(
        {
            "input_fasta": ["bin1", "bin2", "bin3", "bin4", "bin5", "bin6"],
            "A": [True, False, False, False, False, False],
            "B": [False, False, False, False, False, True],
            # bin3 and bin5 heme genes have no kegg_description: not(...) keeps them.
            "C": [True, False, True, False, True, False],
            "D": [True, False, False, False, False, False],
        }
    )
    assert df.equals(true_df)


# --- one reader for every kind of rule sheet ----------------------------------------


def test_summarize_sheet_labels_are_their_own_rules():
    """A Summarize Sheet: labelled by gene_id, no rule column."""
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {"gene_id": ["K00399", "GH2"], "topic_ecosystem": ["eco", "eco"]}
        ).lazy()
    )
    assert compiled.rules == {"K00399": Name("K00399"), "GH2": Name("GH2")}


def test_empty_rule_uses_the_label():
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {"name": ["K1", "both"], "rule": [None, "K1 & K2"], "group": ["g", "g"]}
        ).lazy()
    )
    assert compiled.rules["K1"] == Name("K1")
    assert compiled.needed_features == {"K1", "K2"}


def test_label_lookup_prefers_name_over_gene_id():
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {"name": ["r"], "gene_id": ["K9"], "rule": ["K1"], "group": ["g"]}
        ).lazy()
    )
    assert list(compiled.rules) == ["r"]


def test_repeated_label_in_a_sheet_is_an_error():
    with pytest.raises(RuleError, match=r"Duplicate labels: \['K1'\]"):
        CompiledRules.from_rules(
            rules=pl.DataFrame({"gene_id": ["K1", "K2", "K1"]}).lazy()
        )
