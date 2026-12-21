# Rule Sheets in Python

Import the public Python API from `dram_rules.rules_api`. You can compile a
Rule Sheet before you have annotations. Use `CompiledRules.from_rules(path)`
for a TSV, or pass a Polars DataFrame or LazyFrame as `rules`.

## Compile and inspect a sheet

```pycon
>>> import polars as pl
>>> from dram_rules.rules_api import CompiledRules
>>> rules = pl.DataFrame(
...     {
...         "name": [None, "Example"],
...         "alias": ["pair", None],
...         "rule": ["my_id@Abc | xyz", "@pair"],
...         "group": [None, "Tests"],
...     }
... )
>>> sheet = CompiledRules.from_rules(rules=rules)
>>> sorted(sheet.needed_features_raw)
['my_id@Abc', 'xyz']
>>> sorted(sheet.needed_features)
['MY_ID@ABC', 'XYZ']
>>> sheet.features_by_rules["Example"] == sheet.needed_features_raw
True

```

These three attributes give the Gene IDs as written, uppercased, and as
written per named Rule. They include column qualifiers and IDs in expanded
Aliases, including negated parts. Literal function arguments and unused Aliases
contribute no IDs. Treat the returned collections as read-only. The expression
tree and compiler state are internal.

The Common Alias Sheet is the same one the CLI uses. Pass `common_rules_path`
to replace it or `common_rules_path=None` to use only the sheet's own Aliases.
Use `label_col`, `alias_col` and `group_col` for custom headers and
`function_files` for a sequence of [Python function files](custom_rule_functions.md).
Catch `RuleError` from the same public module for invalid rules or columns.

## Evaluate a sheet

Pass every compiled sheet you plan to evaluate to `Hits.load` together.
It prepares the Gene IDs and registered parsers for those sheets once.
The first argument can be a TSV path, a Polars DataFrame or a LazyFrame.
Continue with the sheet from the previous example.

```pycon
>>> from dram_rules.rules_api import Hits, RuleResults
>>> annotations = pl.DataFrame(
...     {
...         "bin": ["first", "second"],
...         "query_id": ["q1", "q2"],
...         "my_id": ["abc", "other"],
...     }
... )
>>> hits = Hits.load(annotations, [sheet], fasta_column="bin")
>>> result = hits.evaluate(sheet, "genome")
>>> isinstance(result, RuleResults)
True
>>> result["Tests"].sort("genome")["present"].to_list()
[True, False]
>>> hits.evaluate(sheet, "gene")["Tests"]["gene_count"].item()
{'first': 1, 'second': 0}

```

Evaluation returns tables in memory. Use `"sample"` with a mapping file
passed as `mapping` to `Hits.load` or with Sample Columns. The same column
requirements, missing-column warnings and Coverage restrictions apply as in Refine.

| RuleResults attribute | Contents |
| --- | --- |
| `groups` | Group names mapped to Polars frames in sheet order. `result[group]` returns one frame. |
| `label`, `rule_cols` | Label column name and the tuple of columns describing each Rule. |
| `value_cols` | Each Group's value column, one of `present`, `coverage_percentage` or `gene_count`. |
| `abundance` | The abundance column name, or `None`. At gene level the column holds a struct by sample. |
| `genes` | Contributing genes from gene-finding functions at genome or sample level when available, otherwise `None`. |

## Use a named row filter before loading Hits

Enter the filter in `rule`, fill in `alias` and leave `name` blank. A script can use that
Alias directly, even when no named Rule uses it. The example below applies
the same filter to a frame and in a Rule.

```pycon
>>> import polars as pl
>>> from dram_rules.rules_api import CompiledRules
>>> filters = pl.DataFrame(
...     {
...         "name": [None, "Has a passing row"],
...         "alias": ["passes", None],
...         "rule": ["filter_compare(score, >=, 2)", "@passes -> count_rows(>=, 1)"],
...         "group": [None, "Checks"],
...     }
... )
>>> sheet = CompiledRules.from_rules(rules=filters)
>>> rows = pl.DataFrame({"score": [1, 2, None]})
>>> keep = sheet.row_filter("passes", columns=rows.columns)
>>> rows.filter(keep)["score"].to_list()
[2]
>>> rows.with_columns(passes=keep)["passes"].to_list()
[False, True, False]

```

Pass the Alias name without `@`. Nested Aliases and custom row filters work.
Unknown names, non-filter Aliases and functions needing evaluated arguments
or annotation rows raise `RuleError`. Each filter call treats a null result
as false before `not(...)` is applied.

Supply `columns` to check the filter's column arguments and any columns
declared with `needs_columns`. As in a Rule Sheet, `|` can discard a branch
that lacks an input. If the entire filter is unavailable, `row_filter` raises
`RuleError` listing the missing columns, even under negation. Sheet evaluation
warns and omits the affected Rule. Without `columns`, all branches remain
and Polars reports missing referenced columns when resolving the expression.
If a function declares a required column that its expression does not reference,
pass `columns` explicitly. Otherwise `row_filter` raises `RuleError` because
Polars cannot check that dependency.
