# Rule Functions

These functions are available in every rule sheet. The rule language itself
(`&`, `|`, `not(...)`, steps, aliases, and pipes) is described in
[Rule Expressions and Rule Sheets](rules_parser.md). To add functions of your
own, see [Writing Custom Rule Functions](custom_rule_functions.md).

## Calling built-ins from Python

Import any built-in by its Rule Sheet name from `dram_rules.rules_api`.
If you previously imported from `dram_rules.rule_parser.functions`, switch
to `dram_rules.rules_api`. The internal module has been removed.

For example, `at_least(2, (A, B))` takes a `GeneSet` with one row per genome
and one column per part. The result is a NumPy array in the same genome order.

```python
import numpy as np
from dram_rules.rules_api import GeneSet, at_least

genes = GeneSet(np.array([[1, 1], [1, 0]]), ("A", "B"))
assert at_least(2, genes).tolist() == [True, False]
```

In a sheet, the evaluator supplies the annotations and resolves arguments.
In Python, pass `Rows` first to functions that read rows, use `Op(">=")` for
an operator and pass column names as strings. Row filters return Polars
expressions. `cluster` takes `Rows` and a width followed by `GeneSetGenes`
and returns a Polars frame of matching genes. See the
[argument and result types](custom_rule_functions.md).

## Overview

| Function | Kind | Purpose |
| --- | --- | --- |
| `percent(n, genes)` | per-sample | At least `n`% of a gene set's parts are present. |
| `at_least(n, genes, mode=PRESENCE)` | per-sample | At least `n` parts present, or at least `n` matching genes. |
| `cluster(width, genes, n=0, mode=PRESENCE)` | per-sample, reads rows | A gene set's parts sit within `width` genes of each other, or on one contig. |
| `tax(label, regex=false)` | per-sample, reads rows | A sample's taxonomy contains `label`. |
| `count_rows(op, n)` | per-sample, reads rows | The number of annotation rows compares to `n`. |
| `sum_column(col, op, value)` | per-sample, reads rows | A column's total compares to `value`. |
| `filter_contains(col, text, regex=false)` | row filter | Rows whose `col` contains `text`. |
| `filter_compare(col, op, value)` | row filter | Rows whose numeric `col` compares to `value`. |

- **Per-sample** functions give one value per sample, like a gene identifier,
  and can be used anywhere in a rule.
- Functions that **read rows** summarize each sample's annotation rows. Used
  after `->`, they see only the rows the filters before it kept; used on their
  own, they see all rows.
- **Row filters** (`filter_...`) select annotation rows. They can only be used
  before `->`, combined with `&`, `|`, and `not(...)`.

"Sample" here means whatever the refinement reports on: a genome, or a sample from a
mapping file or Sample Columns. Summarize (`dram-rules --summarize`) instead evaluates each gene
on its own and reports the Gene Count: the number of a genome's genes where the
rule holds (and, with a mapping file, its Gene Abundance per sample over those
genes). There, functions that read rows see only that gene's annotation
row, and a gene set's parts count only when they are on that same gene. `cluster`
is the exception: it looks at the whole genome, and holds for the genes in a cluster.

In the signatures below, `op` is a comparison: `>=`, `>`, `<=`, `<`, `==`, or
`!=`. `col` is the name of an annotation column. Arguments with a default, such
as `regex=false`, are optional and given by keyword.

## Gene Sets

`percent`, `at_least` and `cluster` take a **gene set**: a parenthesized list whose parts
are separated by commas or by `|`. Each part is counted separately:

```text
(K00399, K00400, K00401)       three parts
(K00399 | K00400 | K00401)     three parts
(K00399, (K00401 & K00402))    two parts; the second is present only when both genes are
@CytochromeCOxidase            the parts of the alias's list
K00399                         one part
```

A part that is a single gene counts that gene's matching genes in the sample (its
hit count). A part that is an expression, such as `(K00401 & K00402)`, counts
as 1 when the expression is true and 0 otherwise.

## Per-Sample Functions

### `percent(n, genes)`

True when at least `n` percent of the set's parts are present. `n` is an
integer percentage.

```text
percent(50, @CytochromeCOxidase)
percent(60, (A & B, C | D, E))
```

In the second example the set has three parts: `A & B`, `C | D` and `E`.

### `at_least(n, genes, mode=PRESENCE)`

True when the set's total is at least `n`. The `mode` decides what is
counted:

| Mode | What is counted | When to use it |
| --- | --- | --- |
| `PRESENCE` (default) | The number of parts that are present. Each part contributes at most one, even when its genes occur multiple times. | When the rule requires a minimum number of distinct genes, subunits, or pathway steps. |
| `COUNTS` | The total number of matching genes across the parts. Repeated hits contribute to the total. | When copy number, or the combined number of matching genes, is biologically meaningful. |

For example, suppose a genome contains two copies of `A`, no copies of `B`, and
one copy of `C`. Two parts are present, but there are three matching genes in
total. With a threshold of three, the modes differ:

```text
at_least(3, (A, B, C))
at_least(3, (A, B, C), mode=COUNTS)
```

The first expression is false because only `A` and `C` are present. The second
is true because their counts sum to three. A part that is an expression, such
as `(A | B)`, contributes at most one in both modes. `mode` is not case
sensitive.

### `cluster(width, genes, n=0, mode=PRESENCE)`

True when some `width` genes in a row on one contig hold at least `n` of the
set's parts. `n=0`, the default, means all of them. A `width` of `contig` looks
at each contig as a whole, however far apart its genes are. Use it where `at_least`
would accept genes scattered over the genome, such as for an operon:

```text
cluster(3, (K02588, K02586, K02591))           the three next to each other, in any order
cluster(5, (K02588, K02586, K02591))           the same, with up to two other genes between
cluster(contig, (K02588, K02586, K02591))      the three anywhere on one contig
cluster(10, (K00370, K00371, K00374), n=2)     any two of the three within 10 genes
cluster(3, (K00370 | K00371), n=3, mode=COUNTS)    three genes in a row, each with either Gene ID
```

| Mode | What is counted among those genes |
| --- | --- |
| `PRESENCE` (default) | The parts found. A part counts once, even when several genes have it. |
| `COUNTS` | The genes with any of the parts. A gene counts once, even when it has several. `n` must be given. |

- Each part is tested on one gene, as in a [gene group](rules_parser.md#gene-groups):
  `(A | B)` is a gene with either Gene ID, and `(A & B)` a gene with both. To
  test a gene with a row filter, put it in braces:
  `cluster(3, {filter_contains(rank, "A")}, n=3, mode=COUNTS)`.
- Distance is counted in genes, not base pairs, from the `scaffold` and
  `gene_number` columns. After `->`, the genes the filters removed still count
  towards the distance.
- Contigs are never joined, so a cluster cut by the end of a contig is missed.
  In a fragmented assembly, false can mean "not seen together" rather than
  "not together".
- tRNAs have no `gene_number`, so they are never part of a cluster.
- The reported Gene IDs and abundance cover only the clustered genes: those with
  a part, in any `width` genes that hold enough of them. Copies elsewhere in the
  genome don't count.
- Visualize and traits list the clustered genes in `df_genome_genes.tsv` (and
  `df_sample_genes.tsv`), beside the sheet's other tables: one row per rule and
  gene, with its contig, position and Gene IDs.
- Summarize counts the genes in a cluster: `cluster(2, (A, B)) & C` counts the
  genes that are in one and also have `C`.

### `tax(label, regex=false)`

True when any of the sample's annotation rows has a `taxonomy` value
containing `label`. `label` is matched as plain text anywhere in the value; with
`regex=true` it is a regular expression.

```text
tax(g__Methanosarcina)
tax("g__Methano(sarcina|coccoides)", regex=true)
filter_contains(kegg_description, "methyl-coenzyme M reductase") -> tax(p__Halobacteriota)
```

`tax` needs a `taxonomy` column: without one, a rule using it is omitted, or
the `|` part containing it is dropped (see [Missing Columns](#missing-columns)).

### `count_rows(op, n)`

True when the number of the sample's annotation rows compares to `n` with `op`.
It is normally used after row filters:

```text
filter_contains(kegg_description, "nitrate reductase") -> count_rows(>=, 3)
```

A sample with no rows left has a count of 0, so `count_rows(<, 1)` is true for
it.

### `sum_column(col, op, value)`

True when the total of the numeric column `col` over the sample's annotation
rows compares to `value` with `op`. Empty cells are ignored, and a sample with
no rows has a total of 0.

```text
sum_column(heme_regulatory_motif_count, >=, 10)
filter_contains(kegg_description, "cytochrome") -> sum_column(heme_regulatory_motif_count, >=, 10)
```

## Row Filters

### `filter_contains(col, text, regex=false)`

Selects rows whose `col` contains `text`. `text` is matched as plain text
anywhere in the value; with `regex=true` it is a regular expression. Rows with
an empty value are not selected.

```text
filter_contains(kegg_description, "nitrate reductase") -> count_rows(>=, 1)
filter_contains(kegg_EC, "1.7.2.1") -> count_rows(>=, 1)
filter_contains(kegg_description, "nitr(ate|ite) reductase", regex=true) -> count_rows(>=, 1)
```

Plain-text matching means characters such as `.`, `(` and `[` match
themselves, which is usually what EC numbers and descriptions need.

### `filter_compare(col, op, value)`

Selects rows whose numeric `col` compares to `value` with `op`. The column must
hold numbers.

```text
filter_compare(heme_regulatory_motif_count, >=, 4) -> count_rows(>=, 3)
```

## Combining Filters

Row filters combine with `&`, `|`, and `not(...)` before the pipe, and
consecutive filters in a chain are applied one after another. A row with an
empty value doesn't match a filter, so `not(...)` of that filter keeps it. These two rules
are equivalent:

```text
not(filter_contains(kegg_description, "nitrate reductase")) & filter_compare(heme_regulatory_motif_count, >=, 4) -> count_rows(>=, 3)
not(filter_contains(kegg_description, "nitrate reductase")) -> filter_compare(heme_regulatory_motif_count, >=, 4) -> count_rows(>=, 3)
```

## Missing Columns

A rule that needs a column the annotations don't have (`col` of
`filter_contains`, `filter_compare` and `sum_column`, `taxonomy` for `tax`, or
`scaffold` and `gene_number` for `cluster`) is omitted from the output, and the run warns which rules were omitted for which
columns. Inside `a | b`, only the part that needs the missing column is
dropped, so a rule can read whichever of several columns exists:

```text
filter_contains(kegg_description, "nitrate reductase") | filter_contains(kofam_description, "nitrate reductase")
```

See [Missing Annotation Columns](rules_parser.md#missing-annotation-columns).
