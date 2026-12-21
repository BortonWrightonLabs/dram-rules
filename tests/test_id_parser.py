"""`@id_parser`: a --functions file's own parser for an annotation column."""

import textwrap

import polars as pl
import pytest
from click.testing import CliRunner

from dram_rules.cli import main
from dram_rules.hits import Hits
from dram_rules.rule_parser.rules import CompiledRules
from dram_rules.rules_api import RuleFunctionError, default_functions

FAMILIES = """
    import polars as pl
    from dram_rules.rules_api import id_parser

    @id_parser("mydb_id")
    def accession_and_family(col):
        accession = pl.col(col).str.split("|").list.first()
        return pl.concat_list(accession, accession.str.replace(r"\\.\\d+$", ""))
"""
ANNOTATIONS = """\
query_id\tinput_fasta\tmydb_id
bin1_1\tbin1\tFAM7.2|a protein
bin2_1\tbin2\tFAM8.1|another
bin2_2\tbin2\t
"""


def write(tmp_path, name, text):
    (tmp_path / name).write_text(textwrap.dedent(text))
    return tmp_path / name


def compile_rule(rule, *function_files):
    return CompiledRules.from_rules(
        rules=pl.DataFrame({"name": ["r"], "rule": [rule], "group": ["g"]}).lazy(),
        function_files=function_files,
    )


def presence(tmp_path, rule, *function_files, annotations=ANNOTATIONS, **kwargs):
    compiled = compile_rule(rule, *function_files)
    path = write(tmp_path, "anno.tsv", annotations)
    results = Hits.load(path, [compiled], **kwargs).evaluate(compiled, "genome")
    df = pl.concat(results.values())
    return dict(zip(df["genome"], df["present"]))


@pytest.mark.parametrize("rule", ["FAM7", "FAM7.2", "mydb_id@fam7"])
def test_a_registered_parser_reads_its_column(tmp_path, rule):
    path = write(tmp_path, "parsers.py", FAMILIES)
    assert presence(tmp_path, rule, path) == {"bin1": True, "bin2": False}
    # Registered for the sheets loaded with the file only.
    assert presence(tmp_path, rule) == {"bin1": False, "bin2": False}
    assert not default_functions.parsers


def test_a_registered_parser_reads_a_column_of_numbers_as_text(tmp_path):
    path = write(tmp_path, "parsers.py", FAMILIES)
    numbers = "query_id\tinput_fasta\tmydb_id\nbin1_1\tbin1\t12\nbin2_1\tbin2\t7\n"
    found = presence(tmp_path, "mydb_id@12", path, annotations=numbers)
    assert found == {"bin1": True, "bin2": False}


def test_a_parser_for_a_column_the_annotations_lack_warns(tmp_path, caplog):
    path = write(tmp_path, "parsers.py", FAMILIES.replace("mydb_id", "mydb_ids"))
    assert presence(tmp_path, "FAM7", path) == {"bin1": False, "bin2": False}
    assert "mydb_ids" in caplog.text


def test_a_column_both_split_and_parsed_is_an_error(tmp_path):
    path = write(tmp_path, "parsers.py", FAMILIES)
    with pytest.raises(ValueError, match="mydb_id.*parsers.py"):
        presence(tmp_path, "FAM7", path, split_columns={"mydb_id": ";"})


def test_two_files_parsing_one_column_is_an_error(tmp_path):
    paths = [write(tmp_path, f"{n}.py", FAMILIES) for n in ("one", "two")]
    with pytest.raises(RuleFunctionError, match="two.py.*mydb_id.*one.py"):
        compile_rule("K1", *paths)


def test_two_files_splitting_one_column_differently_is_an_error(tmp_path):
    code = """
        from dram_rules.rules_api import id_parser, split_on

        id_parser("mydb_id")(split_on("{sep}"))
    """
    paths = [
        write(tmp_path, f"{name}.py", code.format(sep=sep))
        for name, sep in (("one", ";"), ("two", ","))
    ]
    with pytest.raises(RuleFunctionError, match="two.py:4.*mydb_id.*one.py:4"):
        compile_rule("K1", *paths)


def test_sheets_with_their_own_functions_files_can_share_a_function_name(tmp_path):
    code = """
        from dram_rules.rules_api import GeneSet, PerSample, rule_function

        @rule_function
        def enough(genes: GeneSet) -> PerSample:
            return genes.present.mean(axis=1) >= {least}
    """
    sheets = [
        compile_rule(
            "enough((FAM8.1, K1))",
            write(tmp_path, f"{name}.py", code.format(least=least)),
        )
        for name, least in (("half", 0.5), ("all", 1))
    ]
    annotations = ANNOTATIONS.replace("|another", "")
    hits = Hits.load(write(tmp_path, "anno.tsv", annotations), sheets)
    found = [pl.concat(hits.evaluate(s, "genome").values()) for s in sheets]
    assert [dict(zip(df["genome"], df["present"])) for df in found] == [
        {"bin1": False, "bin2": True},
        {"bin1": False, "bin2": False},
    ]


def test_a_parser_replaces_reading_a_column_by_its_ending(tmp_path):
    path = write(tmp_path, "parsers.py", FAMILIES.replace("mydb_id", "mydb_acc"))
    annotations = ANNOTATIONS.replace("mydb_id", "mydb_acc")
    found = presence(tmp_path, "FAM7", path, annotations=annotations)
    assert found == {"bin1": True, "bin2": False}


def test_a_parser_for_the_genome_column_warns(tmp_path, caplog):
    path = write(tmp_path, "parsers.py", FAMILIES.replace("mydb_id", "input_fasta"))
    presence(tmp_path, "FAM7", path)
    assert "input_fasta is the genome column" in caplog.text


def test_an_id_parser_without_its_column_is_an_error(tmp_path):
    path = write(tmp_path, "parsers.py", FAMILIES.replace('("mydb_id")', ""))
    with pytest.raises(RuleFunctionError, match="parsers.py:5.*needs the column"):
        compile_rule("K1", path)


@pytest.mark.parametrize(
    "column, returns, message",
    [
        ("kegg_id", 'pl.col(col).str.split(",")', "already reads 'kegg_id'"),
        ("scaffold", 'pl.col(col).str.split(",")', "never searched"),
        ("x_id", "pl.col(col).implode()", "whole column"),
        ("x_id", "pl.col(col)", "list of text"),
        ("x_id", "col", "Polars expression"),
        ("x_id", "pl.col(col).nonsense()", "nonsense"),
    ],
)
def test_bad_parsers_fail_when_loaded(tmp_path, column, returns, message):
    code = f"""
        import polars as pl
        from dram_rules.rules_api import id_parser

        @id_parser("{column}")
        def bad(col):
            return {returns}
    """
    path = write(tmp_path, "bad.py", code)
    with pytest.raises(RuleFunctionError, match=message) as error:
        compile_rule("K1", path)
    assert "bad.py" in str(error.value)


def test_every_refinement_uses_a_registered_parser(tmp_path):
    anno = write(tmp_path, "anno.tsv", ANNOTATIONS)
    rules = write(tmp_path, "mine.tsv", "name\trule\tgroup\nseven\tFAM7\tG\n")
    parsers = write(tmp_path, "parsers.py", FAMILIES)
    args = ["-a", anno, "-o", tmp_path / "out", "--functions", parsers]
    args += ["--viz", "--summarize", "--ecos", "none", "--topics", "none"]
    args += ["--viz_custom", rules, "--sum_custom", rules]
    result = CliRunner().invoke(main, [str(a) for a in args])
    assert result.exit_code == 0, result.output
    out = tmp_path / "out" / "SUMMARIZE"
    heatmap = pl.read_csv(out / "mine" / "df_genome.tsv", separator="\t")
    assert heatmap.select("bin1", "bin2").row(0) == (True, False)
    for summary in ("custom_summary", "custom_derived_summary"):
        counts = pl.read_csv(out / f"{summary}.tsv", separator="\t")
        assert counts.select("bin1", "bin2").row(0) == (1, 0)
