# Writing Custom Rule Functions

If the [built-in functions](rule_functions.md) don't express what you need, you
can write your own in Python and use them in rule sheets like any built-in. The
built-in functions are written exactly the same way: see
[`functions.py`](https://github.com/BortonWrightonLabs/dram-rules/blob/main/src/dram_rules/rule_parser/functions.py)
for more examples.

You need to be comfortable with [numpy](https://numpy.org) and
[Polars](https://pola.rs). Functions run in the same environment as dram-rules,
so they can use any package dram-rules already depends on.

## A First Example

Save this as `my_functions.py`:

```python
import polars as pl

from dram_rules.rules_api import (
    Column,
    GeneSet,
    Op,
    PerSample,
    RowFilter,
    Rows,
    rule_function,
)


@rule_function
def majority(genes: GeneSet) -> PerSample:
    """More than half of the set's parts are present."""
    return genes.present.mean(axis=1) > 0.5


@rule_function
def filter_bitscore(col: Column, min_score: float = 60) -> RowFilter:
    """Rows whose score column is at least `min_score`."""
    return pl.col(col).cast(pl.Float64) >= min_score


@rule_function
def mean_column(rows: Rows, col: Column, op: Op, value: float) -> PerSample:
    """The mean of `col` over each sample's rows compares to `value`."""
    means = rows.per_sample(pl.col(col).cast(pl.Float64).mean(), fill=0.0)
    return op(means, value)
```

Then use the functions in a rule sheet:

```text
name	rule	group
mostly-complete	majority((K00370, K00371, K00374))	Custom
strong-hydrogenase-hits	filter_contains(kegg_description, "hydrogenase") -> filter_bitscore(kegg_bitScore, min_score=100) -> count_rows(>=, 2)	Custom
high-mean-score	filter_contains(kegg_description, "cytochrome") -> mean_column(kegg_bitScore, >=, 150)	Custom
```

and load the file with `--functions`:

```bash
dram-rules --annotations raw-annotations.tsv --output_dir out \
    --viz --ecos none --viz_custom my_rules.tsv --functions my_functions.py
```

`--functions` can be given more than once to load several files.

### In the DRAM Pipeline

Give DRAM your functions files with `--functions`, comma separated, and the
sheets whose rules call them with `--viz_custom`, `--traits_custom` or
`--sum_custom`:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev ... \
    --visualize --viz_custom my_rules.tsv --functions my_functions.py
```

DRAM stages the files into the Refine task, so they work with Docker and
Apptainer, and changing one reruns Refine with `-resume`.

### Helper Functions

Only functions decorated with `@rule_function` can be used in rules. Anything
else in the file is ordinary Python, so share code between your functions with
plain helper functions, constants and imports. A helper needs no type hints:

```python
import numpy as np

from dram_rules.rules_api import GeneSet, PerSample, rule_function


def _fraction_present(genes):
    return genes.present.mean(axis=1)


@rule_function
def majority(genes: GeneSet) -> PerSample:
    return _fraction_present(genes) > 0.5


@rule_function
def all_or_nothing(genes: GeneSet) -> PerSample:
    return np.isin(_fraction_present(genes), [0, 1])
```

Keep helpers in the same file as the functions using them. A functions file
can import installed packages, but not another file beside it (`import
my_helpers` fails), and two files given with `--functions` don't see each
other's helpers.

## How a Function Is Defined

Decorate a function with `@rule_function`. Its Python name becomes the name
used in rules, unless you give another with `@rule_function(name="...")`. The
function is returned unchanged, so you can still call it directly, for example
in tests.

Every parameter, and the return value, needs a **type hint**. The hints are
how dram-rules knows what each rule argument is, and they are checked when the
file loads.

### What a Function Returns

The return hint decides where the function can be used in a rule:

| Return hint | Python value to return | Used |
| --- | --- | --- |
| `PerSample` | A numpy array with one number or True/False per sample, in the order of `rows.samples` (or of the gene set's rows). A NaN is an error. | Anywhere a gene identifier can be used. |
| `Genes` | The rows of a [`GeneSetGenes`](#genesetgenes)' `genes` that made the function hold, with all their columns. It holds for the samples that have any. | Anywhere a Gene ID can be used. |
| `RowFilter` | A Polars expression giving True/False per annotation row, such as `pl.col(col) > 1`. A null result, as on an empty cell, counts as False. | Only before `->`. |

Return `Genes` when only some of the genes in the arguments are why the function
holds, as `cluster` does. A rule's abundance and `gene_ids_present` then count
only those genes. For a `PerSample` function they count every gene matching the
Gene IDs in its arguments, and after `->` none. The genes returned are also listed in `df_genome_genes.tsv` and
`df_sample_genes.tsv`. In Summarize, a `Genes` function
is called once with whole genomes as its samples, and holds for the genes it
returns, while a `PerSample` function is called with each gene as a sample.

Functions returning `RowFilter` must be named `filter_...`, and only those may
be. This lets readers of a rule sheet see which calls select rows. A
`PerSample` or `Genes` function with a `Rows` parameter (below) can also be used after
`->`, like `count_rows`.

`not(...)`, `&`, and `|` are part of the rule language and work on both kinds,
so your functions don't need to handle negation or combination.

### Argument Types

Each parameter's hint decides how the matching rule argument is read:

| Hint | Rule argument | Python value |
| --- | --- | --- |
| `int`, `float` | A number, e.g. `50` or `0.5` | `int`, `float` |
| `bool` | `true` or `false` (also `yes`/`no`) | `bool` |
| `str` | Text: `"quoted text"` or a single bare word | `str` |
| `Literal["A", "B"]` | One of these words, in any case, e.g. `mode=b` | the matching string, e.g. `"B"` |
| `int \| Literal["all"]` | A number or that word | `int` or the word |
| `Column` | An annotation column name | `str`; the run stops if the annotations don't have it |
| `Op` | A comparison: `>=`, `>`, `<=`, `<`, `==`, `!=` | an `Op`; call it as `op(values, threshold)` |
| `PerSample` | Any rule expression, e.g. `K00370 & K00371` or an alias | numpy array, one value per sample |
| `GeneSet` | A gene set, e.g. `(K00370, K00371)` | `GeneSet` (below) |
| `GeneSetGenes` | A gene set whose parts are each tested on one gene | `GeneSetGenes` (below) |
| `RowFilter` | A row filter expression | Polars expression |
| `Rows` | Nothing: filled in automatically | `Rows` (below) |

- Parameters with a default are optional, and can be given by keyword in rules:
  `filter_bitscore(kegg_bitScore, min_score=100)`.
- A `*args` parameter takes any number of extra arguments, e.g.
  `def any_of(*parts: PerSample) -> PerSample`.
- `PerSample`, `GeneSet`, `GeneSetGenes`, and `RowFilter` parameters can't have defaults, and
  `**kwargs` isn't supported.
- At most one parameter may be hinted `Rows`. A function with a `Rows`
  parameter reads annotation rows; one without can't be used after `->`.
- Gene IDs inside `PerSample`, `GeneSet` and `GeneSetGenes` arguments are collected
  automatically, so the annotations are searched for them. Literal arguments,
  such as column names, are not.

### `GeneSet`

The parts of a gene set, as in [Gene Sets](rule_functions.md#gene-sets):

| Member | Meaning |
| --- | --- |
| `counts` | `(n_samples, n_parts)` array of hit counts. A part that is an expression, such as `(A & B)`, is 1 or 0. |
| `present` | `counts > 0`, as True/False. |
| `labels` | The rule text of each part, for messages. |

### `GeneSetGenes`

Which genes hold each part of a gene set, for a function that asks where the
genes are, like the built-in
[`cluster`](rule_functions.md#clusterwidth-genes-n0-modepresence). Each part is
tested on one gene, as in `{...}`; a row filter needs its own braces.

| Member | Meaning |
| --- | --- |
| `genes` | Polars DataFrame, one row per gene and part it holds: the sample column, `genome`, `query_id`, `part` (the part's index in `labels`), and `hits` (the Gene IDs that made the gene hold it). Join it to `rows.df` for the genes' other columns. |
| `labels` | The rule text of each part, for messages. |

### `Rows`

The annotation rows a function summarizes: all rows, or the rows left after the
filters before `->`.

| Member | Meaning |
| --- | --- |
| `df` | Polars DataFrame of the annotation rows. |
| `sample_col` | Name of the sample column in `df`. |
| `samples` | Sample names, in output order. |
| `per_sample(agg, fill=0)` | Evaluates the Polars aggregation `agg` for each sample. Returns a numpy array in `samples` order; samples with no rows, or a null result, get `fill`. |
| `filter(predicate)` | The rows where the Polars expression `predicate` is true, as a new `Rows`. |

For example, `rows.per_sample(pl.len())` counts rows per sample, and
`rows.per_sample(pl.col(col).max(), fill=0.0)` gives each sample's largest
value.

### `Op` and `Column`

`Op` is a comparison from the rule. Call it with the values and the threshold:
`op(means, value)` works on numpy arrays and on Polars expressions. `str(op)`
gives the symbol, such as `">="`.

`Column` arguments are plain strings. Your function never sees a missing
column: a rule that needs one is left out of the run, or, inside `a | b`, that
part is dropped (see [Missing Annotation Columns](rules_parser.md#missing-annotation-columns)).

A function that reads a column it isn't given as a `Column` argument declares
it, so rules calling it are left out the same way when the column is missing:

```python
@rule_function(needs_columns=["taxonomy"])
def archaeal(rows: Rows) -> PerSample:
    return rows.per_sample(
        pl.col("taxonomy").str.contains("d__Archaea").any(), fill=False
    )
```

## What Is Checked

When the functions file loads:

- every parameter and the return value have supported type hints;
- the `filter_` prefix matches the `RowFilter` return hint;
- no name clashes with a built-in function or another loaded function, and no
  function is named `not`;
- the file defines at least one `@rule_function` or `@id_parser`;
- its ID parsers are valid (see [Registering a Parser](#registering-a-parser)).

Errors point to the file and line of the function:

```text
my_functions.py:12: rule function 'high': functions returning RowFilter must be named 'filter_...', and only those may be (rename it to 'filter_high')
```

When the rule sheets load, every call to your function is checked like a
built-in: the function exists, the arguments match its parameters, and it is
used in a valid place. While rules are evaluated, every result is checked
against the return hint, and a mismatch says what was returned and how to fix
the function:

```text
Rule 'r': high() has the return hint PerSample (my_functions.py:3) but returned a Polars expression, which is a row filter. If it is a filter, give it the return hint RowFilter and name it 'filter_high'; otherwise return one value per sample (an array of length 2).
Rule 'r': anyof() has the return hint PerSample (my_functions.py:2) but returned a single value (np.True_); expected one value per sample (an array of length 2).
```

An exception raised inside your function is reported with the rule, the call,
and the function's file and line, and the original exception is kept as its
cause, so the full traceback shows where it happened.

### Don't Change Arguments in Place

`PerSample` and `GeneSet` values are shared between rules, so they are given to
your function as read-only arrays. Changing one in place, such as
`x[x > 1] = 1`, raises an error. Compute a new array instead, for example
`np.minimum(x, 1)`.

## Testing Functions

A decorated function is still a plain Python function, so it can be tested
directly. `GeneSet` and `Rows` can be built by hand:

```python
import numpy as np
import polars as pl

from dram_rules.rules_api import GeneSet, Op, Rows
from my_functions import majority, mean_column


def test_majority():
    # Two samples, three parts each.
    genes = GeneSet(counts=np.array([[1, 1, 0], [1, 0, 0]]), labels=("A", "B", "C"))
    assert majority(genes).tolist() == [True, False]


def test_mean_column():
    df = pl.DataFrame({"genome": ["g1", "g1", "g2"], "score": [100.0, 200.0, 50.0]})
    rows = Rows(df, sample_col="genome", samples=["g1", "g2", "g3"])
    assert mean_column(rows, "score", Op(">="), 100).tolist() == [True, False, False]
```

`g3` has no rows, so its mean is the `fill` value, 0.0.

To check the whole path from rule text to result, run `dram-rules` on a small
annotations file with samples that should and shouldn't pass, as described in
[Testing Rule Syntax and Results](rules_parser.md#testing-rule-syntax-and-results).

## Reading Gene IDs Outside a Rule

A script that needs each gene's Gene IDs before the rules run, such as a DRAM
Hook, can read them as dram-rules does instead of parsing the annotation
columns itself. `dram_rules.rules_api` has three functions for this:

| Function | Gives |
| --- | --- |
| `id_columns(columns)` | The names among `columns` that dram-rules searches for Gene IDs: all but those known never to hold any, such as `scaffold`, and Sample Columns. The genome column is left out only when it is named `genome`, so drop `input_fasta` or the like yourself. |
| `parse_ids(col)` | A Polars expression turning column `col` into a list of Gene IDs, e.g. `kegg_id` `K00001/K00002` into `["K00001", "K00002"]`, and `dbcan_id` `GH31_1` into `["GH31_1", "GH31"]`. An empty cell gives an empty list. |
| `match_key(ids)` | A Polars expression giving each id's key. Two ids match when their keys are equal: letter case and the `EC:` prefix don't matter. It takes ids, not lists: explode `parse_ids`' lists first, as below, or use `parse_ids(col).list.eval(match_key(pl.element()))`. |

Compare ids by `match_key` on both sides, never directly: annotations can write
`EC:1.3.1.57` where your list has `1.3.1.57`.

```python
import polars as pl

from dram_rules.rules_api import id_columns, match_key, parse_ids

annotations = pl.DataFrame(
    {
        "query_id": ["gene1", "gene2"],
        "kegg_EC": ["EC:1.3.1.57", None],
        "dbcan_id": [None, "GH31_1"],
    }
)
wanted = pl.DataFrame({"id": ["1.3.1.57", "GH31"]})

gene_ids = annotations.select(
    "query_id",
    pl.concat_list(parse_ids(col) for col in id_columns(annotations.columns)).alias(
        "id"
    ),
).explode("id")
matches = gene_ids.join(wanted, on=match_key(pl.col("id")), how="semi")
# gene1 EC:1.3.1.57, and gene2 GH31
```

A column dram-rules doesn't know is read as one Gene ID per cell. That includes
DRAM's `<database>_ids` columns, which list every hit and not only the best: to
use those, give `parse_ids` a parser, or `--split_column` when running
`dram-rules`.

### Writing a Parser

`parse_ids(col, parser)` reads a column with your own parser. A parser is a
function that takes a column name and returns a Polars expression giving a list
of ids for each cell. Two functions in `dram_rules.rules_api` build the common
ones:

| Function | For cells like | Ids |
| --- | --- | --- |
| `split_on(";")` | `VOG00001; VOG00002` | `VOG00001`, `VOG00002`: the parts between separators, without the spaces around them |
| `find_all(r"MY\d+")` | `kinase [MY12.3]` | `MY12`: every match of the regular expression. Capture groups are ignored |

For anything else, write the function yourself:

```python
import polars as pl

from dram_rules.rules_api import find_all, parse_ids, split_on


def accession_and_family(col):
    """ "FAM7.2|a protein" -> ["FAM7.2", "FAM7"]"""
    accession = pl.col(col).cast(pl.String).str.split("|").list.first()
    return pl.concat_list(accession, accession.str.replace(r"\.\d+$", ""))


annotations = pl.DataFrame(
    {
        "vogdb_ids": ["VOG00001; VOG00002", None],
        "mydb_hits": ["kinase [MY12.3]", ""],
        "famdb_id": ["FAM7.2|a protein", None],
    }
)
gene_ids = annotations.select(
    parse_ids("vogdb_ids", split_on(";")),
    parse_ids("mydb_hits", find_all(r"MY\d+")),
    parse_ids("famdb_id", accession_and_family),
)
```

- Always call your parser through `parse_ids`: it drops empty ids and turns an
  empty cell into an empty list, so your parser needn't.
- Start your own parser with `pl.col(col).cast(pl.String)`, as above: a column
  whose ids are all numbers loads as numbers, and `.str` fails on it.
- Leave letter case and `EC:` alone: `match_key` handles both.
- To let a rule naming a family match its members, give the family's id as well
  as the member's, as above.

This changes only what your script reads. To change what `dram-rules` reads,
register the parser.

### Registering a Parser

To have your rules find the ids in a column dram-rules doesn't know, such as a
custom database's, put its parser in a `--functions` file and decorate it with
`@id_parser` and the column's name:

```python
import polars as pl

from dram_rules.rules_api import id_parser


@id_parser("famdb_id")
def accession_and_family(col):
    """ "FAM7.2|a protein" -> ["FAM7.2", "FAM7"]"""
    accession = pl.col(col).cast(pl.String).str.split("|").list.first()
    return pl.concat_list(accession, accession.str.replace(r"\.\d+$", ""))
```

Rules can now name `FAM7`, or `famdb_id@FAM7` to look in that column only. The
file can hold rule functions too, or only parsers. For one parser on several
columns, stack an `@id_parser` for each.

If the ids are only joined by a separator, `--split_column famdb_id=';'` does it
without a file. A column can have one or the other, not both.

A parser applies to every sheet in that run and nowhere else: a script or Hook
calling `parse_ids` still passes the parser itself. These are errors when the
file loads:

- a column dram-rules knows by name, such as `kegg_id`, because replacing its
  parser would change what the built-in sheets report;
- a column never searched for Gene IDs, such as `scaffold`;
- two parsers for the same column;
- a parser that doesn't return an expression giving a list of text per cell. It
  is tried on an empty column, so it can read only the column it is given.

A parser for a column the annotations don't have, or for the genome column, is
skipped with a warning.

dram-rules reads columns ending in `_EC` or `_acc` by that ending: every EC
number written `EC:3.2.1.4`, or one accession without its version. Your parser
replaces that. For one of DRAM's own columns, such as `kegg_EC`, that can also
change what the built-in sheets report.

## Security

A functions file is ordinary Python and runs with your permissions when it
loads. Only load functions files you wrote or trust.
