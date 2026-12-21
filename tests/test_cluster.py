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
        ("cluster(contig, (A, B))", ["A . . . B"], True),
        ("cluster(CONTIG, (A, B))", ["A . . . B"], True),
        ("cluster(contig, (A, B))", ["A", "B"], False),
        ("cluster(contig, (A, B, C), n=2)", ["A . C", "B"], True),
        ("cluster(contig, A, n=3, mode=COUNTS)", ["A . A . . A"], True),
        ("cluster(contig, A, n=3, mode=COUNTS)", ["A . A", "A"], False),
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
        ("cluster(contig, (A, B), n=3)", "n=3"),
        ("cluster(contigs, (A, B))", "integer or contig"),
    ],
)
def test_cluster_mistakes_are_errors(tmp_path, rule, message):
    with pytest.raises(RuleError, match=message):
        evaluate(tmp_path, rule, ["A B"])


@pytest.mark.parametrize(
    "rule, contigs, abundance, gene_ids",
    [
        ("cluster(2, (A, B))", ["A B", "A"], 11, "A, B"),
        ("cluster(2, (A, B, C), n=2)", ["A B", "C"], 11, "A, B"),
        ("cluster(3, (A, B))", ["A C B . A"], 10101, "A, B"),
        ("cluster(2, (A, B))", ["A B A . A"], 111, "A, B"),
        ("cluster(2, A, n=2, mode=COUNTS)", ["A . A A"], 1100, "A"),
        ("cluster(2, ((A | B), C))", ["A/B C"], 12, "A, B, C"),
        ("cluster(contig, (A, B))", ["A . B", "A"], 101, "A, B"),
        ('filter_contains(rank, "A") -> cluster(2, (A, B))', ["A B", "A"], 11, "A, B"),
        ("at_least(1, (cluster(2, (A, B)), D))", ["A B", "A"], 11, "A, B"),
        ("cluster(2, (A, B)) | C", ["A . B C"], 1000, "C"),
        ("not(cluster(2, (A, B)))", ["A . B"], 0, ""),
        ("cluster(2, (A, B)) & A", ["A B", "A"], 111, "A, B"),
    ],
)
def test_only_the_clustered_genes_count(tmp_path, rule, contigs, abundance, gene_ids):
    names = [
        f"g1_{c}_{i}"
        for c, contig in enumerate(contigs)
        for i, _ in enumerate(contig.split(), 1)
    ]
    mapping = tmp_path / "mapping.tsv"
    lines = [f"{name}\t{10**i}" for i, name in enumerate(names)]
    mapping.write_text("\n".join(["Geneid\ts1", *lines]) + "\n")
    for level, column in [
        ("genome", "mean_sample_abundance"),
        ("sample", "sample_abundance"),
    ]:
        df = evaluate(tmp_path, rule, contigs, level, mapping=mapping)
        row = df.row(0, named=True)
        assert (row[column], row["gene_ids_present"]) == (abundance, gene_ids)


FIRST_GENE = """
from dram_rules.rules_api import Genes, GeneSetGenes, rule_function

@rule_function
def first_gene(genes: GeneSetGenes) -> Genes:
    return {result}
"""


def evaluate_first_gene(tmp_path, result):
    functions = tmp_path / "functions.py"
    functions.write_text(FIRST_GENE.format(result=result))
    compiled = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {"name": ["r"], "rule": ["first_gene((A, B))"], "group": ["g"]}
        ).lazy(),
        function_files=[functions],
    )
    path = write_annotations(tmp_path, {"g1": ["A B"], "g2": ["."]})
    return pl.concat(Hits.load(path, [compiled]).evaluate(compiled, "genome").values())


def test_a_custom_function_can_return_the_genes_that_made_it_hold(tmp_path):
    df = evaluate_first_gene(tmp_path, "genes.genes.sort('query_id').head(1)")
    assert df["present"].to_list() == [True, False]
    assert df["gene_ids_present"].to_list() == ["A", ""]


@pytest.mark.parametrize(
    "result, message",
    [
        ("genes.genes['query_id']", "expected the rows of a GeneSetGenes"),
        ("genes.genes.drop('hits')", "without the column hits"),
        ("genes.genes.with_columns(genome=genes.genes['query_id'])", "g1_0_1"),
    ],
)
def test_a_custom_function_returning_other_genes_is_an_error(tmp_path, result, message):
    with pytest.raises(RuleError, match=message):
        evaluate_first_gene(tmp_path, result)
