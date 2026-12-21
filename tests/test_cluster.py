"""`cluster(...)`: rules that hold only when their genes sit near each other."""

import polars as pl
import pytest
from click.testing import CliRunner

from dram_rules.cli import main
from dram_rules.hits import Hits
from dram_rules.rule_parser.rules import CompiledRules, RuleError


def compile_rule(rule, **kwargs):
    return CompiledRules.from_rules(
        rules=pl.DataFrame({"name": ["r"], "rule": [rule], "group": ["g"]}).lazy(),
        **kwargs,
    )


def write_mapping(tmp_path, contigs):
    """g1's genes, in order, with the abundances 1, 10, 100, ... in sample s1."""
    names = [
        f"g1_{c}_{i}"
        for c, contig in enumerate(contigs)
        for i, _ in enumerate(contig.split(), 1)
    ]
    path = tmp_path / "mapping.tsv"
    lines = [f"{name}\t{10**i}" for i, name in enumerate(names)]
    path.write_text("\n".join(["Geneid\ts1", *lines]) + "\n")
    return path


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


@pytest.mark.parametrize(
    "rule, contigs, count, abundance",
    [
        ("cluster(2, (A, B))", ["A B", "A"], 2, 11),
        ("cluster(3, (A, B))", ["A/B A B"], 3, 111),
        ("cluster(2, (A, B))", ["A . B"], 0, 0),
        ("cluster(contig, (A, B))", ["A . B", "A"], 2, 101),
        ("cluster(2, (A, B)) & A", ["A B", "A"], 1, 1),
        ("cluster(2, (A, B)) | C", ["A B", "C"], 3, 111),
        ("not(cluster(2, (A, B)))", ["A B", "A"], 1, 100),
        ('filter_contains(rank, "A") -> cluster(2, (A, B))', ["A B", "A"], 2, 11),
        ('filter_contains(rank, "D") -> cluster(2, (A, B))', ["A B", "A"], 0, 0),
    ],
)
def test_summarize_counts_the_genes_in_a_cluster(
    tmp_path, rule, contigs, count, abundance
):
    mapping = write_mapping(tmp_path, contigs)
    df = evaluate(tmp_path, rule, contigs, "gene", mapping=mapping)
    assert df["gene_count"][0]["g1"] == count
    assert df["abundance"][0]["s1"] == abundance


def test_summarize_evaluates_a_genes_functions_other_arguments_per_genome(tmp_path):
    functions = tmp_path / "functions.py"
    functions.write_text(
        """
import polars as pl
from dram_rules.rules_api import Genes, GeneSetGenes, PerSample, Rows, rule_function

@rule_function
def where(rows: Rows, needed: PerSample, genes: GeneSetGenes) -> Genes:
    held = [s for s, n in zip(rows.samples, needed) if n]
    return genes.genes.filter(pl.col(rows.sample_col).is_in(held))
"""
    )
    compiled = compile_rule("where(C, (A, B))", function_files=[functions])
    path = write_annotations(tmp_path, {"g1": ["A B", "C"], "g2": ["A B"]})
    [df] = Hits.load(path, [compiled]).evaluate(compiled, "gene").values()
    assert df["gene_count"].to_list() == [{"g1": 2, "g2": 0}]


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
    mapping = write_mapping(tmp_path, contigs)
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
    compiled = compile_rule("first_gene((A, B))", function_files=[functions])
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


def genes_of(tmp_path, rule, contigs, level="genome", **kwargs):
    compiled = compile_rule(rule)
    path = write_annotations(tmp_path, {"g1": contigs, "g2": ["A B"]})
    return Hits.load(path, [compiled], **kwargs).evaluate(compiled, level).genes


def test_results_list_the_clustered_genes_in_contig_order(tmp_path):
    genes = genes_of(tmp_path, "cluster(2, (A, B))", ["B/A A . A", ". A B"])
    assert genes.columns == [
        "name", "genome", "scaffold", "gene_number", "query_id", "gene_ids",
    ]  # fmt: skip
    assert genes.rows() == [
        ("r", "g1", "c0", 1, "g1_0_1", "A, B"),
        ("r", "g1", "c0", 2, "g1_0_2", "A"),
        ("r", "g1", "c1", 2, "g1_1_2", "A"),
        ("r", "g1", "c1", 3, "g1_1_3", "B"),
        ("r", "g2", "c0", 1, "g2_0_1", "A"),
        ("r", "g2", "c0", 2, "g2_0_2", "B"),
    ]


def test_a_gene_in_two_clusters_of_a_rule_is_listed_once(tmp_path):
    rule = "cluster(2, (A, B)) | cluster(2, (A, C))"
    genes = genes_of(tmp_path, rule, ["B A/C C"])
    assert genes.filter(genome="g1")["gene_ids"].to_list() == ["B", "A, C", "C"]


def test_only_clusters_that_made_the_rule_hold_are_listed(tmp_path):
    genes = genes_of(tmp_path, "cluster(2, (A, B)) & C", ["A B C"])
    assert genes["query_id"].to_list() == ["g1_0_1", "g1_0_2"]
    assert genes_of(tmp_path, "not(cluster(2, (A, B))) | C", ["A B"]).is_empty()


def test_a_samples_clusters_are_listed_for_the_sample(tmp_path):
    mapping = write_mapping(tmp_path, ["A B"])
    rule = "cluster(2, (A, B))"
    genes = genes_of(tmp_path, rule, ["A B"], "sample", mapping=mapping)
    assert genes.select("sample", "genome", "query_id").rows() == [
        ("s1", "g1", "g1_0_1"),
        ("s1", "g1", "g1_0_2"),
    ]


def test_no_genes_are_listed_for_other_rules(tmp_path):
    assert genes_of(tmp_path, "{A & B} | A", ["A B"]) is None


def test_visualize_writes_the_clustered_genes_beside_its_tables(tmp_path):
    annotations = write_annotations(tmp_path, {"g1": ["A B"], "g2": ["."]})
    for name, rule in [("near", "cluster(2, (A, B))"), ("plain", "A")]:
        (tmp_path / f"{name}.tsv").write_text(f"name\trule\tgroup\nr\t{rule}\tg\n")
    sheets = f"{tmp_path / 'near.tsv'},{tmp_path / 'plain.tsv'}"
    args = ["-a", str(annotations), "-o", str(tmp_path / "out"), "--viz"]
    result = CliRunner().invoke(main, [*args, "--ecos", "none", "--viz_custom", sheets])
    assert result.exit_code == 0, result.output
    out = tmp_path / "out" / "SUMMARIZE"
    genes = pl.read_csv(out / "near" / "df_genome_genes.tsv", separator="\t")
    assert genes["query_id"].to_list() == ["g1_0_1", "g1_0_2"]
    assert not (out / "plain" / "df_genome_genes.tsv").exists()


@pytest.mark.parametrize("hint", ["int | str", "int | PerSample", "int | float"])
def test_an_int_or_anything_but_words_is_not_a_supported_hint(tmp_path, hint):
    functions = tmp_path / "functions.py"
    functions.write_text(
        f"""
from dram_rules.rules_api import PerSample, rule_function

@rule_function
def odd(x: {hint}) -> PerSample:
    return x
"""
    )
    with pytest.raises(RuleError, match="unsupported type hint for 'x'"):
        compile_rule("odd(3)", function_files=[functions])


def test_summarize_calls_a_genes_function_only_on_the_rows_piped_to_it(tmp_path):
    functions = tmp_path / "functions.py"
    functions.write_text(
        """
from dram_rules.rules_api import Genes, GeneSetGenes, Rows, rule_function

@rule_function
def annotated(rows: Rows, genes: GeneSetGenes) -> Genes:
    assert set(rows.df["rank"]) == {"A"}, "called on rows the filter removed"
    return genes.genes
"""
    )
    rule = 'filter_contains(rank, "A") -> annotated((A, B))'
    compiled = compile_rule(rule, function_files=[functions])
    path = write_annotations(tmp_path, {"g1": ["A . B"], "g2": ["."]})
    [df] = Hits.load(path, [compiled]).evaluate(compiled, "gene").values()
    assert df["gene_count"].to_list() == [{"g1": 2, "g2": 0}]
