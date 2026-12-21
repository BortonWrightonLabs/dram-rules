"""`cluster(...)`: rules that hold only when their genes sit near each other."""

import polars as pl
import pytest

from dram_rules.hits import Hits
from dram_rules.rule_parser.rules import CompiledRules, RuleError


def compile_rule(rule):
    return CompiledRules.from_rules(
        rules=pl.DataFrame({"name": ["r"], "rule": [rule], "group": ["g"]}).lazy()
    )


def write_annotations(tmp_path, genomes, drop=()):
    """`genomes`: {genome: [contig, ...]}; a contig is one word per gene, in
    order: its `/`-separated KOs, or `.` for a gene without any."""
    rows = [
        {
            "query_id": f"{genome}_{c}_{i}",
            "input_fasta": genome,
            "scaffold": f"c{c}",
            "gene_number": i,
            "rank": "D" if ko == "." else "A",
            "kegg_id": None if ko == "." else ko,
        }
        for genome, contigs in genomes.items()
        for c, contig in enumerate(contigs)
        for i, ko in enumerate(contig.split(), 1)
    ]
    path = tmp_path / "anno.tsv"
    pl.DataFrame(rows[::-1]).drop(drop).write_csv(path, separator="\t")
    return path


def evaluate(tmp_path, rule, contigs, level="genome", drop=(), **kwargs):
    compiled = compile_rule(rule)
    path = write_annotations(tmp_path, {"g1": contigs, "g2": ["."]}, drop)
    results = Hits.load(path, [compiled], **kwargs).evaluate(compiled, level)
    return pl.concat(results.values()) if results else None


@pytest.mark.parametrize(
    "rule, contigs, holds",
    [
        ("cluster(3, (A, B, C))", ["A B C"], True),
        ("cluster(3, (A, B, C))", ["C . . B A C"], True),
        ("cluster(3, (A, B, C))", ["A B . C"], False),
        ("cluster(4, (A, B, C))", ["A B . C"], True),
        ("cluster(10, (A, B, C))", ["A B", "C"], False),
        ("cluster(10, (A, B, C))", ["A A B"], False),
        ("cluster(3, (A, B, C), n=2)", ["A . B"], True),
        ("cluster(3, A, n=3, mode=COUNTS)", ["A A . A"], False),
        ("cluster(4, A, n=3, mode=COUNTS)", ["A A . A"], True),
        ("cluster(3, (A, B), n=3, mode=COUNTS)", ["A/B A"], False),
        ("cluster(1, (A, B))", ["A/B"], True),
        ("cluster(2, ((A | B), C))", ["B C"], True),
        ("cluster(2, ((A & B), C))", ["A/B C"], True),
        ("cluster(3, ((A & B), C))", ["A B C"], False),
        ("cluster(2, (kegg_id@a, B))", ["A B"], True),
        ("cluster(2, kegg_id@(A, B))", ["A B"], True),
        ("cluster(2, (pfam_id@A, B)) | A", ["A B"], True),
        ('cluster(2, {filter_contains(rank, "A")}, n=2, mode=COUNTS)', ["A B"], True),
        (
            'cluster(2, {filter_contains(rank, "A")}, n=2, mode=COUNTS)',
            ["A . B"],
            False,
        ),
        ('cluster(2, ({A & filter_contains(rank, "A")}, B))', ["A B"], True),
        ('cluster(2, ({A & not(filter_contains(rank, "A"))}, B))', ["A B"], False),
        ('filter_contains(rank, "A") -> cluster(2, (A, B))', ["A . B"], False),
        ('filter_contains(rank, "D") -> cluster(3, (A, B))', ["A . B"], False),
        ("not(cluster(2, (A, B)))", ["A . B"], True),
    ],
)
def test_cluster_holds_when_its_parts_are_within_width_genes(
    tmp_path, rule, contigs, holds
):
    df = evaluate(tmp_path, rule, contigs)
    present = dict(zip(df["genome"], df["present"]))
    assert present == {"g1": holds, "g2": rule.startswith("not")}


def test_a_sample_without_a_gene_keeps_the_others_apart(tmp_path):
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text("Geneid\ts1\ts2\ng1_0_1\t1\t1\ng1_0_2\t1\t0\ng1_0_3\t1\t1\n")
    df = evaluate(
        tmp_path, "cluster(2, (A, B)) | cluster(3, (A, B, C))", ["A C B"], "sample",
        mapping=mapping,
    )  # fmt: skip
    assert dict(zip(df["sample"], df["present"])) == {"s1": True, "s2": False}


def test_at_the_gene_level_a_cluster_is_one_gene(tmp_path):
    contigs = ["A/B A B"]
    df = evaluate(tmp_path, "cluster(3, (A, B))", contigs, "gene")
    assert df["gene_count"].to_list() == [{"g1": 1, "g2": 0}]


def test_cluster_is_left_out_without_gene_positions(tmp_path, caplog):
    assert evaluate(tmp_path, "cluster(2, (A, B))", ["A B"], drop="gene_number") is None
    assert "gene_number" in caplog.text


@pytest.mark.parametrize(
    "rule, message",
    [
        ("cluster(3, (A, at_least(1, (B, C))))", "can't be inside"),
        ("cluster(0, (A, B))", "width"),
        ("cluster(3, (A, B), n=3)", "n=3"),
        ("cluster(3, (A, B), mode=COUNTS)", "COUNTS needs n"),
    ],
)
def test_cluster_mistakes_are_errors(tmp_path, rule, message):
    with pytest.raises(RuleError, match=message):
        evaluate(tmp_path, rule, ["A B"])
