"""Hits: loading the annotations once and evaluating sheets at any level."""

from pathlib import Path

import polars as pl
import pytest

from dram_rules.hits import Hits
from dram_rules.rule_parser.rules import CompiledRules, RuleError

ANNOTATIONS = """\
query_id\tinput_fasta\tkegg_id\tCompleteness
bin1_1\tbin1\tK00399\t90
bin1_2\tbin1\t\t90
bin2_1\tbin2\tK00399\t80
"""
MAPPING = "Geneid\tS1\tS2\nbin1_1\t1\t0\nbin1_2\t3\t4\nbin2_1\t5\t6\n"
# bin3 has tRNAs but no annotations.
TRNA = """\
input_fasta\tquery_id\tgene_id
bin1\tbin1_contig1\tAla (AGC)
bin3\tbin3_contig1\tVal (GAC)
"""

# bin1's MtrA is a KEGG hit, bin2's a FeGenie one; mydb_id is a custom database.
SCOPED = """\
query_id\tinput_fasta\tkegg_id\tfegenie_id\tmydb_id\tdbcan_id\tdbcan_sub_ec
bin1_1\tbin1\tMtrA\t\tK1\t\t
bin2_1\tbin2\t\tMtrA\t\tGH5\t3.2.1.4
bin2_2\tbin2\tK1\t\t\t\t
"""


def sheet(*rules: str) -> CompiledRules:
    return CompiledRules.from_rules(
        rules=pl.DataFrame(
            {"name": [f"r{i}" for i in range(len(rules))], "rule": rules, "group": "G"}
        ).lazy()
    )


def write(tmp_path: Path, name: str, text: str) -> Path:
    (tmp_path / name).write_text(text)
    return tmp_path / name


def load(tmp_path: Path, *sheets: CompiledRules, annotations=ANNOTATIONS, **files):
    paths = {k: write(tmp_path, f"{k}.tsv", v) for k, v in files.items()}
    return Hits.load(write(tmp_path, "anno.tsv", annotations), sheets, **paths)


def present(dfs: dict[str, pl.DataFrame], unit: str, rule: str = "r0") -> dict:
    """{genome or sample: Presence} of `rule`."""
    df = pl.concat(dfs.values()).filter(pl.col("name") == rule)
    return dict(zip(df[unit], df["present"]))


def in_memory(frame: pl.LazyFrame) -> bool:
    return "SCAN" not in frame.explain().upper()


def test_rows_are_read_once_into_memory_when_a_rule_reads_them(tmp_path):
    hits = load(tmp_path, sheet("count_rows(>=, 1)"), sheet("K00399"), mapping=MAPPING)
    assert in_memory(hits.rows)
    assert in_memory(hits.sample_rows)


def test_rows_stay_on_disk_when_no_rule_reads_them(tmp_path):
    hits = load(tmp_path, sheet("K00399"), mapping=MAPPING)
    assert not in_memory(hits.rows)
    assert not in_memory(hits.sample_rows)


def test_the_sample_level_needs_a_mapping_file(tmp_path):
    compiled = sheet("K00399")
    with pytest.raises(ValueError, match="mapping file"):
        load(tmp_path, compiled).evaluate(compiled, "sample")


def test_sample_level_with_a_mapping_file(tmp_path):
    compiled = sheet("K00399")
    hits = load(tmp_path, compiled, mapping=MAPPING)
    assert hits.samples == ["S1", "S2"]
    # bin1_1 (S1 only) and bin2_1 hold K00399.
    assert present(hits.evaluate(compiled, "sample"), "sample") == {
        "S1": True,
        "S2": True,
    }


def test_trna_rows_reach_every_level_but_not_the_gene_rows(tmp_path):
    compiled = sheet("`Ala (AGC)`", "`Val (GAC)`")
    hits = load(tmp_path, compiled, trna=TRNA)
    assert hits.genomes == ["bin1", "bin2", "bin3"]
    genome = hits.evaluate(compiled, "genome")
    assert present(genome, "genome") == {"bin1": True, "bin2": False, "bin3": False}
    assert present(genome, "genome", "r1") == {
        "bin1": False,
        "bin2": False,
        "bin3": True,
    }
    gene_counts = pl.concat(hits.evaluate(compiled, "gene").values())
    assert gene_counts["gene_count"].struct.unnest().sum_horizontal().sum() == 2
    # Meta and taxonomy read the gene rows, which have no tRNA rows.
    genes = hits.genes.collect()
    assert genes["genome"].unique().sort().to_list() == ["bin1", "bin2"]
    assert genes["Completeness"].null_count() == 0


def test_genome_column_falls_back_to_fasta(tmp_path):
    compiled = sheet("K00399")
    annotations = ANNOTATIONS.replace("input_fasta", "fasta", 1)
    hits = load(tmp_path, compiled, annotations=annotations)
    assert hits.genomes == ["bin1", "bin2"]


def test_annotations_without_a_genome_column_are_an_error(tmp_path):
    annotations = ANNOTATIONS.replace("input_fasta", "bin", 1)
    with pytest.raises(ValueError, match="genome columns"):
        load(tmp_path, sheet("K00399"), annotations=annotations)


def test_a_named_genome_column_is_used_and_never_falls_back(tmp_path):
    annotations = write(tmp_path, "anno.tsv", ANNOTATIONS)
    hits = Hits.load(annotations, [sheet("K00399")], fasta_column="Completeness")
    assert hits.genomes == ["80", "90"]
    with pytest.raises(ValueError, match="the annotations have no contig column"):
        Hits.load(annotations, [sheet("K00399")], fasta_column="contig")


@pytest.mark.parametrize(
    ("rule", "expected"),
    [
        ("MtrA", {"bin1": True, "bin2": True}),
        ("fegenie_id@MtrA", {"bin1": False, "bin2": True}),
        ("kegg_id@mtra", {"bin1": True, "bin2": False}),
        ("mydb_id@K1", {"bin1": True, "bin2": False}),
        ("dbcan_id_ec@GH5;3.2.1.4", {"bin1": False, "bin2": True}),
        ("fegenie_id@MtrA & kegg_id@K1", {"bin1": False, "bin2": True}),
        # A part scoped to a missing column is dropped from `|`.
        ("kegg_id@MtrA | sulfur_id@MtrA", {"bin1": True, "bin2": False}),
    ],
)
def test_a_column_qualifier_scopes_the_gene_id(tmp_path, rule, expected):
    compiled = sheet(rule)
    hits = load(tmp_path, compiled, annotations=SCOPED)
    assert present(hits.evaluate(compiled, "genome"), "genome") == expected


def test_scoped_hits_are_named_and_counted_per_gene(tmp_path):
    compiled = sheet("fegenie_id@MtrA", "MtrA")
    hits = load(tmp_path, compiled, annotations=SCOPED)
    genome = pl.concat(hits.evaluate(compiled, "genome").values())
    assert genome.filter(present=True).select(
        "name", "genome", "gene_ids_present"
    ).rows() == [
        ("r0", "bin2", "FEGENIE_ID@MTRA"),
        ("r1", "bin1", "MTRA"),
        ("r1", "bin2", "MTRA"),
    ]
    genes = pl.concat(hits.evaluate(compiled, "gene").values())
    assert genes["gene_count"].struct.unnest().rows() == [(0, 1), (1, 1)]


# amg_id holds several ids per gene; with no separator it is one whole id.
SPLIT = """\
query_id\tinput_fasta\tamg_id
bin1_1\tbin1\tK00370;1.7.99.4
bin2_1\tbin2\tK00371
"""


@pytest.mark.parametrize(
    ("split_columns", "expected"),
    [
        ({"amg_id": ";"}, {"bin1": True, "bin2": True}),
        (None, {"bin1": False, "bin2": True}),
    ],
)
def test_a_split_column_holds_several_gene_ids(tmp_path, split_columns, expected):
    compiled = sheet("amg_id@(1.7.99.4 | K00371)")
    hits = Hits.load(
        write(tmp_path, "anno.tsv", SPLIT), [compiled], split_columns=split_columns
    )
    assert present(hits.evaluate(compiled, "genome"), "genome") == expected


def test_splitting_a_missing_column_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="no amg_id column to split"):
        Hits.load(
            write(tmp_path, "anno.tsv", ANNOTATIONS),
            [sheet("K00399")],
            split_columns={"amg_id": ";"},
        )


def test_a_qualifier_naming_a_missing_column_omits_the_rule(tmp_path, caplog):
    compiled = sheet(
        "sulfur_id@MtrA", "at_least(1, (K00399, sulfur_id@MtrA))", "K00399"
    )
    hits = load(tmp_path, compiled)
    assert list(
        pl.concat(hits.evaluate(compiled, "genome").values())["name"].unique()
    ) == ["r2"]
    assert "Omitted 2 rules, the annotations lack sulfur_id: r0, r1" in caplog.text


@pytest.mark.parametrize(
    "rule, expected",
    [
        ("fegenie_id@(MtrA)", {"bin1": False, "bin2": True}),
        ("kegg_id+mydb_id@(MtrA & K1)", {"bin1": True, "bin2": False}),
        ("kegg_id+fegenie_id@MtrA", {"bin1": True, "bin2": True}),
        ("fegenie_id@(at_least(1, (MtrA, K9)))", {"bin1": False, "bin2": True}),
        # Only the group is scoped: K1 outside it is found in any column.
        ("kegg_id@(MtrA) & K1", {"bin1": True, "bin2": False}),
        # A column@id inside a scoped group keeps its own column.
        ("kegg_id@(fegenie_id@MtrA)", {"bin1": False, "bin2": True}),
        # A listed column the annotations lack is skipped, as a `|` part is.
        ("fegenie_id+sulfur_id@(MtrA)", {"bin1": False, "bin2": True}),
    ],
)
def test_a_column_scope_reaches_every_gene_id_in_its_group(tmp_path, rule, expected):
    compiled = sheet(rule)
    hits = load(tmp_path, compiled, annotations=SCOPED)
    assert present(hits.evaluate(compiled, "genome"), "genome") == expected


def test_a_gene_in_two_scoped_columns_counts_once(tmp_path):
    annotations = "query_id\tinput_fasta\tkegg_id\tmydb_id\nbin1_1\tbin1\tK1\tK1\n"
    compiled = sheet("at_least(2, kegg_id+mydb_id@K1, COUNTS)", "kegg_id+mydb_id@K1")
    hits = load(tmp_path, compiled, annotations=annotations)
    genome = pl.concat(hits.evaluate(compiled, "genome").values())
    assert genome.select("present", "gene_ids_present").rows() == [
        (False, ""),  # a false rule names no Gene ID
        (True, "KEGG_ID+MYDB_ID@K1"),
    ]
    genes = pl.concat(hits.evaluate(compiled, "gene").values())
    assert genes["gene_count"].struct.unnest().rows() == [(0,), (1,)]


def test_a_scope_whose_columns_are_all_missing_omits_the_rule(tmp_path, caplog):
    compiled = sheet("sulfur_id+iron_id@(K00399)")
    assert not load(tmp_path, compiled).evaluate(compiled, "genome")
    assert "the annotations lack iron_id, sulfur_id: r0" in caplog.text


def aliased_sheet(rule: str) -> CompiledRules:
    """`rule` beside alias @Iron = MtrA."""
    return CompiledRules.from_rules(
        rules=pl.DataFrame(
            {
                "name": ["r0", ""],
                "alias": ["", "Iron"],
                "rule": [rule, "MtrA"],
                "group": ["G", None],
            }
        ).lazy()
    )


def test_a_column_scope_reaches_an_aliases_gene_ids(tmp_path):
    compiled = aliased_sheet("fegenie_id@(@Iron)")
    hits = load(tmp_path, compiled, annotations=SCOPED)
    assert present(hits.evaluate(compiled, "genome"), "genome") == {
        "bin1": False,
        "bin2": True,
    }


@pytest.mark.parametrize("rule", ["fegenie_id@(Iron)", "fegenie_id@Iron"])
def test_a_scoped_gene_id_named_like_an_alias_is_an_error(rule):
    with pytest.raises(RuleError, match="did you mean @Iron"):
        aliased_sheet(rule)


# bin1_1 has K1 and the EC on one gene; bin2 has them on two genes.
GENES = """\
query_id\tinput_fasta\tkegg_id\tfegenie_id\tkegg_EC\tkegg_description
bin1_1\tbin1\tK1\t\tEC:1.2.3.4\tnitrate reductase
bin1_2\tbin1\tK2\t\t\tother
bin2_1\tbin2\tK1\tK2\t\tnitrate reductase
bin2_2\tbin2\t\t\tEC:1.2.3.4\tother
"""


@pytest.mark.parametrize(
    "rule, expected",
    [
        ("{K1 & EC:1.2.3.4}", {"bin1": True, "bin2": False}),
        ("K1 & EC:1.2.3.4", {"bin1": True, "bin2": True}),
        ("{K1 & (EC:1.9.9.9 | EC:1.2.3.4)}", {"bin1": True, "bin2": False}),
        # Scoped: bin2_1's K2 is a FeGenie hit.
        ("kegg_id@{K1 & K2}", {"bin1": False, "bin2": False}),
        ("{kegg_id@K1 & fegenie_id@K2}", {"bin1": False, "bin2": True}),
        ("kegg_id+fegenie_id@{K1 & K2}", {"bin1": False, "bin2": True}),
        # Row filters test the same gene.
        (
            '{EC:1.2.3.4 & filter_contains(kegg_description, "nitrate")}',
            {"bin1": True, "bin2": False},
        ),
        (
            '{filter_contains(kegg_description, "nitrate")}',
            {"bin1": True, "bin2": True},
        ),
        # not(...) alone: any gene without K1.
        ("{not(K1)}", {"bin1": True, "bin2": True}),
        ("{K2 & not(EC:1.2.3.4)}", {"bin1": True, "bin2": True}),
        ("{K1 & not(EC:1.2.3.4)}", {"bin1": False, "bin2": True}),
        # A group inside a group is the same gene.
        ("{K1 & {EC:1.2.3.4 | K2}}", {"bin1": True, "bin2": True}),
        ("{K1 & {EC:1.2.3.4}} | K9", {"bin1": True, "bin2": False}),
    ],
)
def test_a_gene_group_holds_when_one_gene_satisfies_it(tmp_path, rule, expected):
    compiled = sheet(rule)
    hits = load(tmp_path, compiled, annotations=GENES)
    assert present(hits.evaluate(compiled, "genome"), "genome") == expected


def test_gene_ids_present_names_the_genes_a_group_matched(tmp_path):
    compiled = sheet("{K1 & EC:1.2.3.4} | K2")
    hits = load(tmp_path, compiled, annotations=GENES)
    genome = pl.concat(hits.evaluate(compiled, "genome").values())
    # bin2 has K1 and the EC on different genes, so only K2 is named.
    assert genome.select("genome", "gene_ids_present").rows() == [
        ("bin1", "EC:1.2.3.4, K1, K2"),
        ("bin2", "K2"),
    ]


def test_gene_ids_present_names_only_ids_that_made_a_group_hold(tmp_path):
    compiled = sheet("{K1 | not(K2)}")
    hits = load(tmp_path, compiled, annotations=GENES)
    genome = pl.concat(hits.evaluate(compiled, "genome").values())
    # bin2_1 carries K2 too, but K2 only appears negated.
    assert genome.select("genome", "gene_ids_present").rows() == [
        ("bin1", "K1"),
        ("bin2", "K1"),
    ]


def test_at_least_counts_the_genes_satisfying_a_group(tmp_path):
    annotations = GENES + "bin1_3\tbin1\tK1\t\tEC:1.2.3.4\tother\n"
    compiled = sheet(
        "at_least(2, ({K1 & EC:1.2.3.4}), mode=COUNTS)",
        "at_least(2, ({K1 & EC:1.2.3.4}, K2))",
    )
    hits = load(tmp_path, compiled, annotations=annotations)
    genome = hits.evaluate(compiled, "genome")
    assert present(genome, "genome") == {"bin1": True, "bin2": False}
    assert present(genome, "genome", "r1") == {"bin1": True, "bin2": False}


def test_a_row_filter_alias_tests_the_groups_gene(tmp_path):
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {
                "name": ["r0", ""],
                "alias": ["", "Nitrate"],
                "rule": [
                    "{@Nitrate & EC:1.2.3.4}",
                    'filter_contains(kegg_description, "nitrate")',
                ],
                "group": ["G", None],
            }
        ).lazy()
    )
    hits = load(tmp_path, compiled, annotations=GENES)
    assert present(hits.evaluate(compiled, "genome"), "genome") == {
        "bin1": True,
        "bin2": False,
    }


def test_gene_groups_at_the_sample_and_gene_levels(tmp_path):
    mapping = "Geneid\tS1\tS2\nbin1_1\t1\t0\nbin2_1\t1\t1\nbin2_2\t0\t1\n"
    compiled = sheet(
        "{K1 & EC:1.2.3.4}", '{K1 & filter_contains(kegg_description, "nitrate")}'
    )
    hits = load(tmp_path, compiled, annotations=GENES, mapping=mapping)
    samples = hits.evaluate(compiled, "sample")
    assert present(samples, "sample") == {"S1": True, "S2": False}
    assert present(samples, "sample", "r1") == {"S1": True, "S2": True}
    genes = pl.concat(hits.evaluate(compiled, "gene").values())
    assert genes["gene_count"].struct.unnest().rows() == [(1, 0), (1, 1)]


def test_a_gene_group_is_a_subunit_of_coverage(tmp_path):
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {
                "name": ["r0"],
                "rule": ["{K1 & EC:1.2.3.4} & K2"],
                "rule_options": ['{"coverage":"subunits"}'],
                "group": ["G"],
            }
        ).lazy()
    )
    hits = load(tmp_path, compiled, annotations=GENES)
    genome = pl.concat(hits.evaluate(compiled, "genome").values())
    assert dict(zip(genome["genome"], genome["coverage_percentage"])) == {
        "bin1": 1.0,
        "bin2": 0.5,
    }


# Abundances are powers of two, so each sum names the Hits (gene, Gene ID) in it.
GENE_ABUNDANCES = "Geneid\tS\nbin1_1\t1\nbin1_2\t2\nbin2_1\t4\nbin2_2\t8\n"


@pytest.mark.parametrize(
    "rule, abundance, gene_ids",
    [
        # Hits: K1 on bin1_1 (1) and bin2_1 (4); K2 on bin1_2 (2) and bin2_1 (4);
        # EC:1.2.3.4 on bin1_1 (1) and bin2_2 (8).
        ("K1", 5, "K1"),
        # A false `|` part contributes nothing.
        ("(K1 & K9) | K2", 6, "K2"),
        ("K1 & K9", 0, ""),
        # A Hit reached by two parts counts once.
        ("K1 | (K1 & K2)", 11, "K1, K2"),
        ("{K1 & not(K2)} | K1", 5, "K1"),
        # A group contributes its Gene IDs on the genes it matched.
        ("{K1 & EC:1.2.3.4}", 2, "EC:1.2.3.4, K1"),
        ("{K1 & not(K2)}", 1, "K1"),
        # Nothing is inferred from not(...) or row filters.
        ("{not(K1)}", 0, ""),
        ('{filter_contains(kegg_description, "nitrate")}', 0, ""),
        ("K2 & not(K9)", 6, "K2"),
        # A function call contributes all it contains, where it is true.
        ("at_least(2, (K1, K9, K2))", 11, "K1, K2"),
        ("at_least(3, (K1, K9, K2)) | EC:1.2.3.4", 9, "EC:1.2.3.4"),
    ],
)
def test_abundance_counts_the_hits_that_made_the_rule_true(
    tmp_path, rule, abundance, gene_ids
):
    compiled = sheet(rule)
    hits = load(tmp_path, compiled, annotations=GENES, mapping=GENE_ABUNDANCES)
    sample = pl.concat(hits.evaluate(compiled, "sample").values())
    assert sample.select("sample_abundance", "gene_ids_present").row(0) == (
        abundance,
        gene_ids,
    )


@pytest.mark.parametrize(
    "rule, mode, expected",
    [
        # K1's Hits (1 + 4), not scaled by the coverage.
        ("K1 & K9", "subunits", (0.5, 5, "K1")),
        ("K1, K9", "steps", (0.5, 5, "K1")),
        # One step, false.
        ("(K1 & K9)", "steps", (0.0, 0, "")),
    ],
)
def test_a_coverage_rule_sums_the_hits_of_its_true_parts(
    tmp_path, rule, mode, expected
):
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {
                "name": ["r0"],
                "rule": [rule],
                "rule_options": [f'{{"coverage":"{mode}"}}'],
                "group": ["G"],
            }
        ).lazy()
    )
    hits = load(tmp_path, compiled, annotations=GENES, mapping=GENE_ABUNDANCES)
    sample = pl.concat(hits.evaluate(compiled, "sample").values())
    assert (
        sample.select(
            "coverage_percentage", "sample_abundance", "gene_ids_present"
        ).row(0)
        == expected
    )
