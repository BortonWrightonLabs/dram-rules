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
