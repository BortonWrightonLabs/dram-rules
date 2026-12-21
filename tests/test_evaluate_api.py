import polars as pl
import pytest
from polars.testing import assert_frame_equal

from dram_rules.rules_api import CompiledRules, Hits, RuleResults


def test_sheet_types_are_public_exports():
    from dram_rules import rules_api

    for cls in (CompiledRules, Hits, RuleResults):
        assert cls.__name__ in rules_api.__all__
        assert getattr(rules_api, cls.__name__) is cls
    assert not hasattr(rules_api, "NotAnExport")


def test_evaluate_polars_without_files(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    sheet = CompiledRules.from_rules(
        rules=pl.DataFrame({"name": ["A"], "group": ["g"]})
    )
    rows = pl.DataFrame({"input_fasta": ["bin"], "query_id": ["q"], "kegg_id": ["A"]})
    hits = Hits.load(rows, [sheet])
    result = hits.evaluate(sheet, "genome")
    assert isinstance(result, RuleResults)
    assert result["g"]["present"].to_list() == [True]
    with pytest.raises(ValueError, match="mapping"):
        hits.evaluate(sheet, "sample")
    assert not list(tmp_path.iterdir())


def test_multiple_sheets_share_hits_at_every_level(tmp_path, caplog):
    functions = tmp_path / "parsers.py"
    functions.write_text(
        "from dram_rules.rules_api import id_parser, split_on\n"
        "id_parser('tag')(split_on('!'))\n"
    )
    first = CompiledRules.from_rules(
        rules=pl.DataFrame({"name": ["A"], "group": ["g"]}),
        function_files=[functions],
    )
    second = CompiledRules.from_rules(
        rules=pl.DataFrame(
            {
                "name": ["B", "Unavailable"],
                "rule": ["B", 'filter_contains(missing, "x") -> count_rows(>=, 1)'],
                "group": ["g", "omitted"],
            }
        ),
    )
    annotations = pl.DataFrame(
        {"bin": ["one", "two"], "query_id": ["q1", "q2"], "tag": ["A!B", "A"]}
    )
    path = tmp_path / "annotations.tsv"
    annotations.write_csv(path, separator="\t")
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text("Geneid\tS1\tS2\nq1\t2\t0\nq2\t0\t3\n")
    expected = {}
    for source in (path, annotations, annotations.lazy()):
        hits = Hits.load(source, [first, second], fasta_column="bin", mapping=mapping)
        assert hits.evaluate(first, "gene")["g"]["gene_count"].item() == {
            "one": 1,
            "two": 1,
        }
        for level in ("gene", "genome", "sample"):
            result = hits.evaluate(second, level)
            assert list(result) == ["g"]
            frame = result["g"]
            if level == "gene":
                assert frame["gene_count"].item() == {"one": 1, "two": 0}
            else:
                frame = frame.sort(level)
                assert frame["present"].to_list() == [True, False]
            assert result.abundance in frame.columns
            assert_frame_equal(frame, expected.setdefault(level, frame))
    assert "missing" in caplog.text
