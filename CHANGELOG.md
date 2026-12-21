# Changelog

All notable changes to this project will be documented in this file.

## 0.4.0 - 2026-12-21

### Features

- Add accession hmm parsing ([381d6cd](https://github.com/BortonWrightonLabs/dram-rules/commit/381d6cd88c8db71bc24334f7e3a54806884d2b3e))


- Add gene_ids to heatmap hover ([7deefbd](https://github.com/BortonWrightonLabs/dram-rules/commit/7deefbdca28887af9f96977bec31a6d58ac6e6cb))

  For each rule, catch which gene_ids are present in that rule,
  in a comma seperated list, and add that to the hover for the heatmap.

  Have to adjust some outputs for the dfs for the pivots.


- Allow use of brack or parenthesis for grouping ([22f5980](https://github.com/BortonWrightonLabs/dram-rules/commit/22f598044933b6ecf5b8cd8313854dd7a2828b08))


- Show rule name in heatmap ([e5d42af](https://github.com/BortonWrightonLabs/dram-rules/commit/e5d42af44aecf9eef4bee9b01f12662bafa9acf4))


- Rule function registry, typed rule functions and user functions ([a8e84b9](https://github.com/BortonWrightonLabs/dram-rules/commit/a8e84b946f1662ef79d569ecb14d0052b45063d2))

  Rule functions are now defined once, as plain Python functions decorated
  with @rule_function (dram_rules.rules_api). Type hints on the parameters
  decide how each rule argument is read, and the return hint (PerSample or
  RowFilter) decides where the function can be used. Built-ins live in
  rule_parser/functions.py and use the same API, and users can add their
  own with --functions FILE (repeatable). See docs/rule-functions-spec.md.

  Compiling rules (RuleCompiler) matches each call to its function,
  converts its arguments, and checks placement when the sheets load: row
  filters only before `->`, per-sample values everywhere else. Gene IDs
  are collected from sub-rule arguments automatically. Errors name the
  rule, quote aliases as written, and give the chain of aliases an error
  is in. While evaluating, every function result is checked against its
  return hint, with a message saying what was returned and how to fix it.
  User functions get read-only views of shared arrays.

  Language changes (bundled sheets migrated, outputs unchanged):
  - keyword arguments and comparison operators (>=, >, <=, <, ==, !=)
  - at_least(n, group, mode=PRESENCE|COUNTS), mode optional
  - column_count_values -> filter_compare(...) -> count_rows(...);
    column_sum_values -> sum_column
  - filter_contains and tax match plain text unless regex=true; tax now
    honours pipe filters
  - not() is part of the language, like & and |, and works on row filters
    and per-sample values
  - path_steps/path_subunits replaced by rule_options {"coverage": ...};
    mixed coverage settings in one heatmap group are an error at load time
  - probable-iron-reduction also requires heme_regulatory_motif_count

  Also removes the unused step-order graph (trees_by_rules) and the
  networkx dependency.


- Taxonomy Label select relabels the y-axis by rank ([7449617](https://github.com/BortonWrightonLabs/dram-rules/commit/7449617dfd5dcad3ea229d1c775f4c660ad0a15c))

  With 'Show Taxonomy on Y Axis' ticked, the first genome chart is labelled
  '<rank> | <genome>' for the chosen rank (genome alone when the lineage has
  no such rank). Previously the select was ignored and genomes sharing a
  lineage collapsed onto one full-lineage row.


- One evaluate for every Evaluation Level; read every kind of rule sheet ([991aef8](https://github.com/BortonWrightonLabs/dram-rules/commit/991aef8636e1986373ea671ab1c070cd3fdf4f6c))

  - rules.evaluate replaces evaluate_cycles, evaluate_rules and
    evaluate_rules_on_anno. The genome and sample levels give Presence or
    Coverage (plus abundance), as before. The gene level gives the Gene Count
    per genome, evaluated one genome at a time so per-gene arrays stay small.
  - build_present_map only allocates Gene IDs with hits. Gene IDs without hits
    still read as zeros.
  - Rule sheets find their label column (name, label, gene_id). The rule
    column is optional, and an empty rule is its label, so Summarize Sheets
    load as they are.
  - A repeated label is always an error, and make_product names the sheet in
    the message.


- Dram-rules command with a summarize step for custom sheets ([62fb390](https://github.com/BortonWrightonLabs/dram-rules/commit/62fb390335aaa42453f04c68e8d1cf343101acc6))

  - New `dram-rules` command (cli.py; also `python -m dram_rules`) with the
    shared options and the summarize step: --summarize/--sum/-s, --sum_custom,
    --trna_path. dram_viz is unchanged.
  - make_summarize.py evaluates each custom Summarize Sheet at the gene level
    and writes the custom Summary Collection to summarize/custom_summary.xlsx
    (one worksheet per Group, sorted as distill sorts) and .tsv. Columns: the
    label, gene_description/module/header/subheader when present, then a Gene
    Count per genome. The label column is `name` when sheets disagree.
  - tRNA rows each count as their own gene, so tRNAs sharing a contig are no
    longer overcounted as in distill.
  - Coverage options at the gene level are an error naming the rule, checked
    before annotations load.
  - Adds xlsxwriter (fastexcel for tests).


- --topics and --ecos choose built-in Summarize Sheets ([d2982fb](https://github.com/BortonWrightonLabs/dram-rules/commit/d2982fbb850f67505c63fb860a2b1f4ef7607a5d))

  Each is written as its own Summary Collection, topic_summary and
  ecosystem_summary, next to custom_summary. The defaults match distill's
  (all four topics, all five ecosystems). legacy and default in --ecos are
  visualize-only and an error for summarize. "" selects no built-in sheets.


- None, like "", turns off the built-in --topics/--ecos sheets ([0e188a1](https://github.com/BortonWrightonLabs/dram-rules/commit/0e188a14eec4b719548d3eeffbc4bbacf4c54fe8))


- Dram-rules --viz runs several visualize sheets in one run ([653df50](https://github.com/BortonWrightonLabs/dram-rules/commit/653df50064a7901ddf83afe416fc035996439136))

  --ecos and --viz_custom choose the sheets; each gets
  <output_dir>/visualize/<sheet>/ with its heatmaps and tables, which are
  now always written. Hits, the mapping file and the taxonomy load once
  for every sheet. make_product is now the visualize step module, and
  dram_viz/dram.viz point at dram-rules. A sheet with no Group column
  fails at compile time, naming the sheet.


- Dram-rules --traits, --dashboard/--port and --no_save ([0712161](https://github.com/BortonWrightonLabs/dram-rules/commit/07121619b41efd5f52a37013175a4de91bb373b4))

  --traits evaluates the built-in traits sheet as visualize does, into
  <output_dir>/traits/; --traits_custom adds sheets beside it in
  traits/default/ and traits/<stem>/. --dashboard serves the run's one
  visualize or traits sheet (more is an error before any evaluation) and
  still writes outputs; --no_save writes nothing and makes --output_dir
  optional. A Dashboard with no output_dir no longer saves on creation.


- --port without --dashboard is an error ([e3b5c3e](https://github.com/BortonWrightonLabs/dram-rules/commit/e3b5c3e4db5067b64d87498313adb21f4276ed89))


- -lc/-acc/-gc override custom sheets' columns; every step evaluates on one shared Hits load before anything is written ([2eeb38c](https://github.com/BortonWrightonLabs/dram-rules/commit/2eeb38c1ab9c66b159d03e3c4e57aeab29b9f922))

  - --custom_label_column/-lc, --custom_alias_column/-acc, --custom_group_column/-gc
    set the columns of every custom sheet (viz, traits, sum); built-in sheets keep
    the lookup. A custom sheet without an override column is an error naming it.
  - Hits are built once in the CLI for every Gene ID of every step; tRNA rows get
    their own Hits, added for summarize only.
  - visualize now only evaluates; save_visualized/serve write and serve after
    every step has evaluated, so an evaluation failure leaves no outputs. The
    dashboard is served last, after summarize is written.
  - --mapping with --sum logs that summarize ignores it.
  - make_summarize.add_trna is now read_trna (the tRNA rows alone).


- Derive ecosystem summaries from the visualize rule sheets ([#74](https://github.com/BortonWrightonLabs/dram-rules/pull/74)) ([1a74997](https://github.com/BortonWrightonLabs/dram-rules/commit/1a749973eb281c0bea67cabe64badfdc8814b6f6))

  Ecosystem summaries are now built each run from the visualize ecosystem
  sheets instead of the hand-kept distill_*.tsv sheets, which had drifted
  from them: one row per Gene ID the sheet's rules look up (aliases
  expanded, negated ones included), with the rules, modules and Groups
  using it and a description from the Description Tables.

  - Ecosystem sheets move to data/ecosystems/<eco>.tsv; the --ecos names
    are read from that folder and shared by visualize and summarize. The
    distill_*.tsv sheets are deleted.
  - Description Tables, each winning over the ones before: the dbCAN
    fam-activities table (kept byte for byte, so the whitespace hooks skip
    it), the built-in topic Summarize Sheets, the hand-curated
    gene_descriptions.tsv, then --descriptions custom tables. A Family;EC
    Gene ID is described from the sheet as <module>; <group>; <name>.
  - Built-in sheets are strict: a Gene ID or CAZy family without a
    description stops the run before anything is written, and a test
    guards it. --viz_custom sheets are not strict and, with --sum, write
    custom_derived_summary.
  - gene_descriptions.tsv describes every Gene ID the built-in sheets use,
    including CAZy's Note text for the families the 2022 dbCAN table
    lacks (CE19, CE20, GH174, GH176, GH177, GH179-GH184, GH187, PL43,
    PL44).
  - aquatic: the hydrogenase rules use the FeFe_group*/NiFe_group* Gene
    IDs instead of the misnamed hmm@ ones.
  - Topic and --sum_custom Summarize Sheets are unchanged.

  BREAKING CHANGE: ecosystem_summary's label column is now gene_id, rule
  and group are new, and pathway, header and subheader are gone. The
  built-in ecosystem sheets moved from data/rules_<eco>.tsv to
  data/ecosystems/<eco>.tsv.


- Add all to --ecos and --topics ([#75](https://github.com/BortonWrightonLabs/dram-rules/pull/75)) ([c0499c3](https://github.com/BortonWrightonLabs/dram-rules/commit/c0499c3bf79a5e0bc2ebb086560dc351411363ce))

  --ecos all runs every Ecosystem Sheet (the keys of ECOSYSTEMS, never legacy
  or default) and --topics all every topic Summarize Sheet (TOPICS). all is
  expanded in split_choices, so a sheet added to data/ecosystems/ is picked up
  with no CLI edit, and names given twice run once (all,gut runs gut once).
  The help texts list the names from the same constants, and a test keeps
  built-in sheet names off all, none, default and legacy.

  Summarize now skips the visualize-only --ecos names (legacy and default)
  with one warning on the dram.rules logger instead of stopping the run, so
  --ecos gut,legacy --viz --sum draws both and summarizes gut.

  A summarize run whose --viz_custom sheets share a file name now stops with a
  usage error before any sheet compiles. custom_derived_summary names its
  worksheets by file stem, so a/x.tsv and b/x.tsv used to keep only the last
  one, silently. The check is the one visualize's sheet folders already used,
  now shared as check_unique.


- Sample Columns in the annotations stand in for a mapping file ([#80](https://github.com/BortonWrightonLabs/dram-rules/pull/80)) ([5254a0c](https://github.com/BortonWrightonLabs/dram-rules/commit/5254a0c8ce7430e589d5973fd84e907be4455b3b))

  * feat: Sample Columns in the annotations stand in for a mapping file

  Annotations can carry a mapping's abundances as Sample Columns, one per
  Sample headed `sample:<name>`, so DRAM can publish them with its
  annotations and a later run needs no mapping file.

  - join_mapping(annotations, path, gene_column, genome_column) returns the
    annotations unchanged with the mapping's Samples joined on the right as
    Sample Columns (Float64, null where the mapping has no row). It joins by
    gene or by genome as load_mapping decides, and fails on a Sample Column
    the annotations already have.
  - load_mapping is split into read_mapping (first column + Samples, wide),
    mapping_key (gene or genome, and its errors) and means_and_abundances;
    its outputs are unchanged.
  - Hits.load reads annotations' Sample Columns when no --mapping is given:
    as genome abundances when every gene of each genome has the same values
    (so a genome's tRNA rows still belong to its Samples), as gene
    abundances otherwise. --mapping wins, with a warning naming the ignored
    columns. Sample Columns are dropped before Hits and rows are built, so
    they are never searched for Gene IDs or read by rules.
  - SAMPLE_COLUMN_PREFIX in definitions.py, which stays standard library
    only so DRAM can import it in containers without dram-rules'
    dependencies.

  Tests: join_mapping by gene and by genome, no-match and collision errors;
  the CLI gives the same tables from -m and from Sample Columns, by gene and
  by genome, including a tRNA rule with genome abundances (fails if the
  level detection is removed), --mapping winning with its warning, and a
  rule looking up a value only a Sample Column holds finding nothing.

  * fix: a gene mapping with some genes unmapped stays gene-level as Sample Columns

  Level detection dropped rows with no abundance before checking whether
  each genome's genes agree, so a genome with only one mapped gene looked
  uniform and gene abundances were read as genome abundances: the genome's
  unmapped genes then counted toward its Samples. The check now runs over
  every row, an empty cell counting as a value, and the empty rows are
  dropped afterwards. The CLI equivalence test gains a gene mapping with
  one gene per genome (red before the fix).

  Review cleanups: GENOME_MAPPING with the other test constants; names that
  say what they hold (sample_cols, genes_with_sample_cols,
  most_values_in_a_genome; "attached mapping" is a glossary avoid term); a
  folders() test helper for side-by-side runs.

  * perf: Sample Columns level check groups only mapped genes again

  Empty rows are dropped before the per-genome check again; a genome counts as
  uniform only when all its genes are mapped, counted from the genome column
  in a separate read. On 4M genes x 57 Samples with 10% of genes mapped this
  brings peak memory back from 8.1 GB to 6.4 GB, at about 0.5 s more run time.

  Fixes: 6a27329


- Derive the annotation columns each rule needs ([#84](https://github.com/BortonWrightonLabs/dram-rules/pull/84)) ([007c025](https://github.com/BortonWrightonLabs/dram-rules/commit/007c025388921edd1daac595634e66b067994ab1))

  A rule that needs a column the annotations lack is now omitted, as for a
  failed include_when, instead of stopping the run with an error. Inside
  `a | b`, only the part that needs the missing column is dropped, so a rule
  can read whichever of several columns exists. Columns come from a call's
  Column arguments and from @rule_function(needs_columns=...), which tax uses
  for taxonomy. The run warns which rules were omitted for which columns, since
  a misspelled column name omits its rule too.

  Rules:
  - NitrateReductaseFilter reads kegg_description or kofam_description, so
    probable-iron-reduction works on annotations with only KOfam descriptions.
  - The shipped sheets drop every all_columns_present: the columns now follow
    from the rules. Without heme_regulatory_motif_count, probable-iron-reduction
    reports from its other evidence instead of being omitted; the taxonomy rules
    are still omitted without taxonomy. all_columns_absent stays.


- Add Rule Tiers to rule sheets ([#86](https://github.com/BortonWrightonLabs/dram-rules/pull/86)) ([02b8f10](https://github.com/BortonWrightonLabs/dram-rules/commit/02b8f103328de00d7f8634ca7bd0e3d082a5adfa))

  * feat: add Rule Tiers to rule sheets

  Rule sheets take an optional tier column: one uppercase letter, A most
  trusted, empty for not rated. Visualize and traits tables carry it as one
  column, and the heatmap shows it on hover.

  * feat: show Rule Tiers in hand-written summaries

  Summarize Sheets keep their tier column in each worksheet and table, blank
  for rules that aren't rated. Derived Summarize Sheets have none: each row is
  a Gene ID that rules of different tiers may share.

  * rules: tier the traits sheet from the PI's confidence levels

  Confidence level 1 is tier A, level 2 is tier B.


- Visualize sheets keep their own label column ([58f9b44](https://github.com/BortonWrightonLabs/dram-rules/commit/58f9b44cbbfb0d81a1f52e7934a67f75b72536d0))

  Visualize and traits sheets labelled by `label`, `gene_id` or the -lc
  column kept their rules' names only as `name`: load_sheet renamed the
  label column, dropping any `name` column the sheet had, because the
  heatmaps and tables read `name`. Rule Results now carry the label
  column, so the tables and heatmaps keep it as the sheet has it. Sheets
  labelled `name`, every built-in one included, are unchanged.


- Wide tables have one row per rule, abundance in its own table ([4a3ca1a](https://github.com/BortonWrightonLabs/dram-rules/commit/4a3ca1a327885841bbb28d4b82f8f83757a16726))

  With a mapping file, abundance was part of the wide tables' row key: a
  rule got one row per distinct abundance (eng_sys on 2,093 genomes:
  3,154 rows for 130 rules), and nothing said which genome a value
  belonged to. The key was every column but a hand-kept exclude list.

  The wide tables now pivot on the columns Rule Results name as
  describing each rule (label, Group, long_name, tier): one row per rule,
  one column per genome or sample. Abundance gets wide tables of its own,
  df_genome_abundance.tsv (Mean Sample Abundance) and
  df_sample_abundance.tsv (Sample Abundance), with the same layout. The
  rounding that kept float noise from splitting rows is gone. Runs
  without a mapping file write the same tables as before.


- Write tables under SUMMARIZE/ and heatmaps under VISUALIZE/, as DRAM publishes them ([5d4bcc6](https://github.com/BortonWrightonLabs/dram-rules/commit/5d4bcc6579105b1fe1e241212afb5bb6c2fb4a35))

  dram-rules now writes the layout DRAM's Refine publishes, so DRAM can
  copy the output as it is instead of moving each file:

    SUMMARIZE/                    the Summary Collections
    SUMMARIZE/<sheet>/            each visualize sheet's tables, needed_features.txt
    SUMMARIZE/TRAITS/[<sheet>/]   the traits tables
    VISUALIZE/<sheet>/            each visualize sheet's heatmaps
    VISUALIZE/TRAITS/[<sheet>/]   the traits heatmaps

  The Dashboard saves its downloads to the sheet's VISUALIZE/ folder. Since
  visualize and traits now share these folders, a visualize sheet named
  TRAITS is an error when --traits is given.

  BREAKING CHANGE: the visualize/, traits/ and summarize/ output folders
  are gone. Tables and summaries are under SUMMARIZE/, heatmaps under
  VISUALIZE/, and traits under TRAITS/ inside each.


- Column@id counts only the hits in one annotation column ([f80d0be](https://github.com/BortonWrightonLabs/dram-rules/commit/f80d0be5212201817d844702b09e23d6547716f0))

  `fegenie_id@MtrA` holds for a FeGenie MtrA hit and not for MtrA found in
  another column, so a sheet can scope a Gene ID to one database or to an
  Extension's own column (`amg_genes@K00370`) instead of a generated regex.
  Any column works, a custom database's `<label>_id` included; a computed
  column (`dbcan_id_ec`) is named by its own name. Scoped hits are named
  `COLUMN@ID` in gene_ids_present, and a Derived Summarize Sheet keeps the
  scoped Gene ID as its row, described by the id after the `@`.

  The hits are still matched in one join, then filtered by column: a second
  join on the same hits held them all in memory (10x the peak on a real run).
  Wall time, peak memory and outputs of a full run are unchanged.

  BREAKING CHANGE: a qualifier always names a column. One the annotations
  lack omits the rule with the "annotations lack" warning (only that part
  inside `a | b`), where it used to be decorative: `Fe@MtrA` now needs a
  `Fe` column.


- A column@id naming a column never searched is an error ([bf0842f](https://github.com/BortonWrightonLabs/dram-rules/commit/bf0842f496f78631a21c9d535f34dba33d6109c2))

  `rank@K00370` or `genome@K00370` could never match: those columns are
  never searched for Gene IDs. The sheet now fails to load, naming the rule
  (and alias), instead of the rule silently never holding. The columns are
  NON_ID_ANNOTATION_COLUMNS, the list the Hits are built from, now with
  query_id too.


- Col@[...] scopes every gene ID in a group, a+b@ several columns ([514fa37](https://github.com/BortonWrightonLabs/dram-rules/commit/514fa37819a63e46695584187f7b17ea545e363a))

  The @ that scopes one Gene ID to a column ([#102](https://github.com/BortonWrightonLabs/dram-rules/pull/102)) now scopes any part of
  a rule, up to the whole rule, and can name several columns:

    amg_genes@[K00370, K00371, K00374]         a whole rule
    fegenie_id@[MtrA & MtrB] & K02588          part of one
    amg_genes@[@NitrateReduction]              an alias's ids
    fegenie_id+iron_id@MtrA                    several columns

  So the DRAM-v Extension's sheet can write each rule as a plain gene set
  scoped once to amg_genes. A Gene ID with its own column keeps it, and
  columns read by function arguments are not affected.

  A Gene ID scoped to several columns is one lookup, so a gene found in
  two of them counts once and at_least(..., COUNTS) still gets a count.
  Listed columns the annotations lack are skipped, as `|` parts are;
  lacking them all omits the rule with the missing-column warning. Gene
  IDs are checked against alias names by value, so a scope can't hide an
  alias name missing its '@'.


- --split_column COLUMN=SEPARATOR reads a column holding several Gene IDs ([6788cc0](https://github.com/BortonWrightonLabs/dram-rules/commit/6788cc0934bd0c86b9d6949080c8a4dd420d6db1))

  A column dram-rules doesn't know is one Gene ID per cell, so a Hook's
  column listing every id of a gene (`amg_id`: `K00370;1.7.99.4`) never
  matched. `--split_column amg_id=';'` splits it, and `amg_id@K00370`
  matches. The writer of the column names the separator, since no single
  character is safe for every database: CAMPER ids hold `;`, FASTA headers
  `|`, RGI's names spaces.

  Without the option every column reads as before. Naming a column the
  annotations lack stops the run.


- {...} holds when one gene satisfies everything inside ([9f580d7](https://github.com/BortonWrightonLabs/dram-rules/commit/9f580d7218e9bd67832784ff1809535e708852e7))

  `K12345 & EC:1.2.3.4` holds when two different genes carry the two ids;
  a same-gene rule could only be written as text row filters, which skip
  Gene ID matching and name no genes. A gene group, `{K12345 & EC:1.2.3.4}`,
  holds for a sample when one of its genes carries both, and counts those
  genes, so it works in `&`, `|`, steps, `at_least(..., COUNTS)` and
  coverage like a Gene ID.

  Inside braces, Gene IDs, `col@`, aliases and row filters all test the
  same gene; `col@{...}` scopes the ids inside. Steps and functions that
  summarise a sample are an error when the sheet loads. A group inside a
  group is the same gene, and `{not(K1)}` is any gene without K1.
  `gene_ids_present` names only the ids of the genes a group matched.

  A group reads only its own Hits, joined to annotation rows only for its
  row filters or for a group a gene without its ids could satisfy. At the
  gene level each group's genes are found once for every genome: once per
  genome took 158 s for 100 groups on 855k annotation rows, now 2.6 s. On
  that full run 500 `{KO & EC}` groups take 21 s and 2.28 GB, against 27 s
  and 2.26 GB for the same rules in `[...]`; the built-in sheets run as
  on main, with the same outputs.


- Abundance counts only the Hits that made the rule true ([c2c4e03](https://github.com/BortonWrightonLabs/dram-rules/commit/c2c4e030517f929dfb2776389d19724b14320613))

  At the genome and sample levels, Sample Abundance (and Mean Sample
  Abundance) sums a rule's contributing Hits, each once: a `|` part only
  where it is true, `&` parts and steps where all are, a function call's
  contents where the call is true, a gene group only on the genes it
  matched. `not(...)` and row filters contribute nothing. Coverage rules
  sum their true parts' Hits and are no longer scaled by
  coverage_percentage. `gene_ids_present` names the same Gene IDs, so a
  false rule names none. The gene level is unchanged.



### Bug Fixes

- Make duplicate checking have a flag ([194e4de](https://github.com/BortonWrightonLabs/dram-rules/commit/194e4dec3691edf0d63108d1bf0b9f20d3534847))


- Pass all default columns for rules parsing outside base meta columns ([e391836](https://github.com/BortonWrightonLabs/dram-rules/commit/e39183636b88c449bc797e5222cbb96823efef46))


- Match EC nums with/without EC: prefix ([51a953f](https://github.com/BortonWrightonLabs/dram-rules/commit/51a953fb16a19629c09f80d707f0ea931a279c45))


- Raise error if no group or backup group defined on row ([894d9ac](https://github.com/BortonWrightonLabs/dram-rules/commit/894d9accb8a75d5985eb930618ab302e5cc3e83a))

  If no group entry or backup group entry defined, raise error instead of silently eating the row


- Check what group col is before filling in backup group columns ([63a5397](https://github.com/BortonWrightonLabs/dram-rules/commit/63a5397863a5bacbdf809be425b13fb9414adae0))


- Backup group check fix part 2, electric boogaloo ([1b098eb](https://github.com/BortonWrightonLabs/dram-rules/commit/1b098ebf7f0d6a2065af6961738e9d7cfbfe79cb))


- Add missing group values to ag rules ([977b9d8](https://github.com/BortonWrightonLabs/dram-rules/commit/977b9d8db814cd284f7b3208713a21cf85660445))


- Evaluator bugs in not(), at_least COUNTS, missing columns and caching ([474c660](https://github.com/BortonWrightonLabs/dram-rules/commit/474c660443027603b90c7fbbc27c07bed8e11a9e))

  - not() after a filter in a pipe raised TypeError (not_() got an unexpected
    'masks' argument). not() now always negates its own argument; inside a
    pipe a negated filter is ANDed with the filters before it.
  - at_least(n, COUNTS, ...) never counted: eval_cycle cast hit counts to
    bool, so COUNTS behaved like PRESENCE. Counts are kept; path_steps still
    counts steps, not hits. The mode is now case-insensitive. This makes
    Cyc2 (rules_common.tsv) work, e.g. A. ferrooxidans now scores Iron
    Oxidation = true.
  - filter_contains on a missing column was silently ignored, so the pipe
    ran unfiltered. It now raises a RuleError like filter_compare, and the
    message shows the rule_options to skip the rule instead.
  - evaluate_rules (the traits path) now honours rule_options include_when,
    parsed once into CompiledRules.rule_options; it previously ignored it.
    probable-iron-reduction in traits_rules.tsv now requires
    kegg_description, so traits runs without KEGG skip it instead of
    failing. Existing taxonomy include_when options on traits now apply too.
  - tax/column_count_values/column_sum_values crashed with a ShapeError when
    a sample had no annotation rows; that sample is now False.
  - get_val_cols built an AssertionError without raising it.
  - functools.cache on Evaluator methods was shared by the whole class and
    kept every Evaluator (and its annotations) alive; caches are now
    per instance.


- Build taxonomy tree by lineage path ([c373cab](https://github.com/BortonWrightonLabs/dram-rules/commit/c373cab2bf3a08c0da904ebac3b18dd427a8739b))

  Partial lineages (e.g. 'Unclassified Bacteria') no longer recurse forever,
  and empty ranks shared across lineages (f__, g__) no longer merge their
  children into each other's branches.


- Mixed-case gene ids get their abundance with --mapping ([4b5d2d4](https://github.com/BortonWrightonLabs/dram-rules/commit/4b5d2d4c02949cb608a976ebd2bcda269c6b2152))

  The abundance join compared uppercased hits against the rules' original
  spelling, so ids like McrA summed to 0. Also fix --save_dataframes with
  --mapping, which assumed every table had a genome column. Adds an
  end-to-end CLI test.


- Plot genomes without a full taxonomy lineage ([3a52594](https://github.com/BortonWrightonLabs/dram-rules/commit/3a525949e8601679a7001bd4990a05849417977f))

  The taxonomy filter only matched 7-rank lineages, so genomes with a
  partial or missing taxonomy never appeared. Match any leaf of the tree
  and always keep genomes that have no taxonomy.


- Keep decimal abundances in mapping files ([0116573](https://github.com/BortonWrightonLabs/dram-rules/commit/01165730f868e30a6d6d2710ae052148dd508d55))

  Column types were guessed from the first 100 rows, and ignore_errors turned
  later decimals in an integer-looking column into null, then 0. Infer from
  all rows and let malformed files fail loudly.


- Rules that read annotation rows work with --mapping ([6496e39](https://github.com/BortonWrightonLabs/dram-rules/commit/6496e390fab0fe23b1005c4714dbf21645aac320))

  Per-sample evaluation passed the raw annotations, which have no sample
  column, so count_rows, sum_column and tax() crashed. Give it the annotation
  rows of each sample: every gene with a non-zero abundance in that sample.


- Accept a label column other than name ([975a24d](https://github.com/BortonWrightonLabs/dram-rules/commit/975a24d0f8d765f57f0c56bf0ac913614d287086))

  Rule loading honoured --label_column (and the 'label' backup), but
  evaluation and the heatmaps read 'name', so every group came out empty and
  the run crashed. Rename the chosen column to 'name' once, on load.


- Plot genomes whose lineage is a prefix of another's ([6356d05](https://github.com/BortonWrightonLabs/dram-rules/commit/6356d054eef5b46f056d66cbe61323c3c860cf0c))

  The taxonomy filter only matched leaf nodes, so a genome at an inner node
  (d__B;p__C next to d__B;p__C;c__X) never appeared. Node ids are whole
  lineages, so match each genome against every selected node.


- Round abundances in the wide tables' row key ([2f39b37](https://github.com/BortonWrightonLabs/dram-rules/commit/2f39b37e2efafd5f86314510119859fcf09eec4d))

  mean_sample_abundance and sample_abundance are part of the wide tables' row
  key. Means that are equal on paper but were summed in a different order differ
  in their last bits, which split a rule's rows and changed the row count from
  run to run. They are now rounded to 10 significant figures (ABUNDANCE_SIG_FIGS)
  in the wide tables only; the vertical tables keep the full values.

  On the merged drep bins data with its mapping file, three runs now give
  identical wide tables (eng_sys genome: 3,131 rows every run).


- Deduplicate the built-in Summarize Sheets so plain --sum runs ([8fdc3c6](https://github.com/BortonWrightonLabs/dram-rules/commit/8fdc3c657172952c0580887afa84bf64ccf8bec4))

  The built-in Summarize Sheets repeated labels and failed the duplicate
  check, and distill_bgc/distill_eng_sys wrote the Gene ID Cyc2, which the
  default Common Alias Sheet defines as an alias. Deduplicate the sheets and
  write @Cyc2, so `dram-rules --sum` runs with the built-in sheets and the
  default -c.

  Tests drop the fake built-in sheets fixture and use the real sheets: the
  CLI tests use the default -c, the topic/ecosystem tests check the real
  sheets' Groups, and tests of custom sheets alone skip the built-ins.


- Match CARD and RGI hits to antibiotic resistance rules ([#83](https://github.com/BortonWrightonLabs/dram-rules/pull/83)) ([3ca7229](https://github.com/BortonWrightonLabs/dram-rules/commit/3ca722986d70531dc429d767dcd7fb9d1d941244))

  Rules name CARD ARO numbers and AMR gene families, but CARD's MMseqs2 hits
  carry the ARO number only inside card_description
  ("gb|AAF86697.1|ARO:3001817|ACC-3 ..."), and RGI joins several gene
  families, drug classes and resistance mechanisms in one cell with "; ".
  Read as whole cells, neither matched, so --use_card alone satisfied no ARO
  rule and a gene in two RGI families matched neither.

  card_description now yields its ARO numbers, and the three RGI multi-value
  columns split on ";" and strip spaces. Other columns parse as before.


- Keep rows with empty cells when a row filter is negated ([#85](https://github.com/BortonWrightonLabs/dram-rules/pull/85)) ([4232be4](https://github.com/BortonWrightonLabs/dram-rules/commit/4232be4cfd45a64877f21ebee34ebe9d0ae989fd))

  * fix: keep rows with empty cells when a row filter is negated

  A row filter gives null on an empty cell, and not(null) is null, so
  not(filter_...) dropped every row whose column was empty instead of keeping
  it. With `|` across two columns, a row with one empty and one non-matching
  cell was dropped too. Every row filter's result, built-in or user-written,
  now counts null as False before not(), & and | combine it.

  Rules:
  - hemeCount (in probable-iron-reduction) now counts multiheme genes without a
    KEGG or KOfam description, so more genomes can be called probable iron
    reducers.

  * feat: reject NaN results from rule functions

  numpy reads NaN as True, so a NaN from a per-sample rule function silently
  counted as present. The run now stops with an error naming the function, its
  source line and the samples with NaN, as it already does for results of the
  wrong type or shape. No built-in function returns NaN.


- Draw abundance heatmaps when annotations have Completeness ([#87](https://github.com/BortonWrightonLabs/dram-rules/pull/87)) ([445d0dc](https://github.com/BortonWrightonLabs/dram-rules/commit/445d0dc2eba9496eeba4f4690b0b67301b0cc53d))

  With --mapping, annotations with Completeness or Contamination crashed at
  the heatmap step: the abundance heatmaps read the abundance column from
  the Meta group, which has none. They now skip Meta, and the dashboard
  looks for the abundance column in every group, not only the last one.

  A visualize sheet whose rules include_when all leaves out is now skipped
  with a warning, as summarize writes nothing for one; it crashed before.


- Strip spaces from split ids; read whole EC numbers from cazy_subfam_ec ([3862c77](https://github.com/BortonWrightonLabs/dram-rules/commit/3862c77399e65a26ea3de0908e0055c50402d345))

  split_on now strips each id, so "; "-joined cells no longer give ids with
  a leading space that never match. split_stripped did the same for RGI's
  columns and is folded into it.

  cazy_subfam_ec matched fragments of DRAM1's "_or_"-joined cells
  ("4.2.2.", "1", "-"); it now finds whole EC numbers only, partial
  ("3.2.1.-") and preliminary ("4.2.2.n1") ones included.


- Count dbCAN subfamily hits toward their CAZy family ([dea3349](https://github.com/BortonWrightonLabs/dram-rules/commit/dea33497f80ab28e6416752ee584fe1366bb9132))

  dbCAN reports most hits as a subfamily or model variant (GH13_26,
  GT2_Glycos_transf_2), so rules naming the family (GH13, GT2) never
  matched them. A dbcan_id hit now also gives its family as a Gene ID,
  and so does the computed dbcan_id_ec: GH13_26 with EC 3.2.1.68 matches
  GH13;EC:3.2.1.68. Rules naming a subfamily still match only it.

  On raw-anno-63-plus-with-taxa.tsv, Starch/Glycogen goes from 2 to 140
  genomes present, and each ecosystem gains 4-7% more present
  (genome, rule) pairs.


- Read every *_EC annotation column as EC numbers ([651fb35](https://github.com/BortonWrightonLabs/dram-rules/commit/651fb35ce8047b9533fef01e7a27170c04cfd74c))

  Only kegg_EC, kofam_EC and camper_EC were read as EC numbers. Others,
  such as DRAM2's dbcan_EC ("EC:2.4.1.-; EC:3.1.1.6; ..."), fell back to
  the whole cell and matched only when a gene had a single EC. Any column
  ending in _EC now gives one Gene ID per EC number in it, partial
  ("EC:2.4.1.-") and preliminary ("EC:4.2.2.n1") ones included; those
  match only a rule naming the same EC.


- Match TCDB hits by TC number, subfamily and family ([9adc08f](https://github.com/BortonWrightonLabs/dram-rules/commit/9adc08f5ca0b1103cc388c480569dabaad7e235f))

  tcdb_id had no parser, so the whole cell ("2.A.7.1.6-O31792") was the
  only Gene ID, and rules naming a TC number (2.A.7.1.6), subfamily
  (2.A.7.1) or family (2.A.7) never matched. A tcdb_id hit now gives the
  hit, its TC number, subfamily and family. Not the subclass (2.A) or
  class (2): too broad.

  The built-in sheets wrote 1,214 TCDB IDs with "_" where DRAM writes
  "-" (2.A.6.2.7_P24177): 1,212 in the assim topic sheet and two in
  eng_sys. None could match. They now use "-", and a test checks every
  built-in sheet's TCDB IDs.

  On raw-anno-63-plus-with-taxa.tsv: eng_sys Biocide-Efflux-(General) goes
  from 151 to 162 genomes present; the other ecosystems are unchanged.
  The assim topic summary's total Gene Count goes from 182,811 to 634,417,
  mostly from the 11 rows pairing a KO with the ABC family 3.A.1, which
  now count every ABC transporter (~35,000 genes each).


- Log every module under the dram_rules logger ([59e1aa2](https://github.com/BortonWrightonLabs/dram-rules/commit/59e1aa2f29d9766435b89c8430887f17bbb93bab))

  Modules logged under three names: dram.viz, dram.rules and drams.rules
  (a typo). A caller that configured one of them missed the others'
  messages. Every module now uses logging.getLogger(__name__), so all of
  them sit under "dram_rules"; configure that one name. A test fails on
  any other getLogger call in the package.


- Label genomes with an empty rank by genome name alone ([89d74e3](https://github.com/BortonWrightonLabs/dram-rules/commit/89d74e3dbcc65b22b9a758688792007150aa3c44))

  With "Show Taxonomy on Y Axis", a genome whose chosen rank was empty
  ("g__") was labelled "g__ | genome1". It now gets its genome name, the
  same as a genome whose lineage stops before that rank.


- Name the mapping file rows that match no gene or genome ([5536d50](https://github.com/BortonWrightonLabs/dram-rules/commit/5536d50c4c3a764d4c9ef1dd2265a2ae15144cda))

  When a mapping file's first column matched neither the annotations' gene
  names nor their genome names, the run stopped without saying which names
  were wrong. It now lists up to 5 of them (and how many more), read as
  whichever kind matched more names so the list points at the likely
  typos, and says genome names are the input FASTA file names.


- A --fasta_column the user names never falls back ([917cccc](https://github.com/BortonWrightonLabs/dram-rules/commit/917cccc8464a38700148c41bd02f1bcf362f29f2))

  Without --fasta_column, the genome column is still the first of
  input_fasta, fasta and sample the annotations have. A column named with
  --fasta_column must now be in the annotations: a typo, or a column a run
  didn't add, used to fall back to the genome column and report per
  genome without a word.

  BREAKING CHANGE: --fasta_column no longer has a default of input_fasta,
  and naming it no longer falls back. A caller that always passes
  --fasta_column input_fasta, as DRAM does, must stop passing it to keep
  reading annotations that name genomes in fasta or sample.


- Name the missing column when --fasta_column names one ([ab62e38](https://github.com/BortonWrightonLabs/dram-rules/commit/ab62e3849b4909d6f419215e522089507aeeedb4))

  The error listed the fallback columns, which a named column no longer
  has: "--fasta_column contig: the annotations have no contig column".



### Rules

- Update common rules with new dram_db hmms ([2e37190](https://github.com/BortonWrightonLabs/dram-rules/commit/2e37190e4488625d53909a79833887cd1f316399))


- Update trait rules ([1c8eb14](https://github.com/BortonWrightonLabs/dram-rules/commit/1c8eb1434afeae5529c7e939812d823bcd8cb85e))


- Update common rules with new iron rules for traits ([ebae146](https://github.com/BortonWrightonLabs/dram-rules/commit/ebae146a3cd89e9c4565cb0ac548537b606f921c))


- Update common rules with new iron rules for traits ([cf5a84a](https://github.com/BortonWrightonLabs/dram-rules/commit/cf5a84a8309fd4af10ca1623792a20464976d5a5))


- Add SoxXA, SoxYZ and SoxB aliases to the common rules ([d4dfcc2](https://github.com/BortonWrightonLabs/dram-rules/commit/d4dfcc2ea8a31bbe4beae75bcd8ba07741dbf608))

  The aquatic sheet's Sulfur-Oxidation-Sox rule uses them; without them
  --ecos aquatic stopped on an undefined alias.


- Update common and gut rules with new antiobiotic rules ([93905d6](https://github.com/BortonWrightonLabs/dram-rules/commit/93905d6c68871244c315e2c48b093c7e5d01ed29))


- Update gene descriptions with antiobiotic genes ([a56f107](https://github.com/BortonWrightonLabs/dram-rules/commit/a56f1071dc43623c0f0eb58ce5119fc513bba451))


- Update common rules ([54c2707](https://github.com/BortonWrightonLabs/dram-rules/commit/54c27077a523e1c0983a34061118599f33262757))


- Add EC:2.8.3.22 description ([c748b55](https://github.com/BortonWrightonLabs/dram-rules/commit/c748b55aa41eea56a7160a680521bbf513fc832e))

  succinyl-CoA---L-malate CoA-transferase, named from KEGG ENZYME and
  checked against the KOfam KO definitions (smtAB, K14471/K14472).


- Update common rules ([f589736](https://github.com/BortonWrightonLabs/dram-rules/commit/f589736c21f236fd4d66e7b993830827946dde56))


- Update common rules ([05f4c1e](https://github.com/BortonWrightonLabs/dram-rules/commit/05f4c1e9e440893151095001e286b022c848ce88))


- Write built-in KOs in upper case ([a340f1a](https://github.com/BortonWrightonLabs/dram-rules/commit/a340f1ab5d34cfd36098e4946726a356cadfdd6c))

  Matching ignores case, but summaries keep a Gene ID as written, so
  aquatic's ecosystem_summary rows read "k08094" where every other sheet
  reads "K08094". Upper-case the 12 KOs on the aquatic Rump and Serine
  Pathway rules; aquatic's counts are unchanged.

  The energy topic sheet listed vanillin dehydrogenase twice, as K21802
  under the CAMPER polyphenol module and as k21802 under Hydrocarbons; a
  topic sheet allows a Gene ID once, and the lower-case spelling got
  round that. Drop the Hydrocarbons row.

  A test fails on a lower-case KO in any built-in sheet.



### Documentation

- Add rule functions language and API spec ([adee24a](https://github.com/BortonWrightonLabs/dram-rules/commit/adee24abeb6ae8f159f48a632f8f2ca5f9070af8))


- User docs for rules and rule functions; migration hints ([2231b90](https://github.com/BortonWrightonLabs/dram-rules/commit/2231b905b6180a63d73d7a2b87403c1e08cfb385))

  Add user documentation, written to also replace DRAM2's rules_parser.md:
  - docs/rules_parser.md: rule sheets, the rule language (function calls,
    not(), row filters and pipes), rule_options include_when and
    coverage, changes from earlier syntax, and troubleshooting
  - docs/rule_functions.md: reference for the built-in functions
  - docs/custom_rule_functions.md: writing, loading and testing your own
    rule functions

  Remove the design spec, now superseded by these docs.

  Rules using removed syntax now say what to write instead: path_steps,
  path_subunits, column_count_values and column_sum_values name their
  replacements, and a choice word passed before an optional choice
  parameter (e.g. at_least(2, PRESENCE, [...])) suggests mode=PRESENCE.


- Describe the dram-rules command, its steps, sheets, outputs and Gene Counts ([bd05845](https://github.com/BortonWrightonLabs/dram-rules/commit/bd058451c7bc5d1019f9fd409eebadb6fd2d51d3))

  - README: the three steps and their flags, --ecos/--topics/custom sheets,
    -lc/-acc/-gc, --mapping, genome column lookup, the output layout, the
    dashboard rules, and Summarize Sheets and Summary Collections.
  - rules_parser.md, custom_rule_functions.md: dram-rules replaces the removed
    dram_viz flags; pipeline sections note DRAM switches to dram-rules when it
    bumps the submodule.
  - rule_functions.md: what functions see when summarize evaluates each gene.


- Call visualize, traits and summarize refinements, not steps ([e5337cf](https://github.com/BortonWrightonLabs/dram-rules/commit/e5337cf3e2f537ed533d2fe2ac93e3a19e2c5eb1))

  A Step is one comma-separated part of a Rule; DRAM2 now calls these
  three Refinements of its Refine stage. Wording only.


- Say PRs land with merge commits unless squashed or rebased ([e47bf8b](https://github.com/BortonWrightonLabs/dram-rules/commit/e47bf8b5f9143935bae5cc561f76421936cb848a))


- DRAM passes custom rule functions with --functions ([ff7e15e](https://github.com/BortonWrightonLabs/dram-rules/commit/ff7e15e86c3432672dbd6f16606b029716348caf))

  DRAM now stages functions files into Refine with its --functions param, so
  the ext.args workaround (and the TRAITS and PRODUCT_HEATMAP processes it
  named) is gone.



### Performance

- Speed up present-map building and rule loading; fix pfam/cazy parsing ([09acbf4](https://github.com/BortonWrightonLabs/dram-rules/commit/09acbf41059355e1f846fb3e983e284538debd24))

  prepare_present_map_df processed every annotation column in sequence on
  the full frame (cast, explode, uppercase), then unpivoted ~47M rows before
  the join discarded almost all of them. Each column is now its own lazy
  branch, concatenated and collected once. ~6.5s -> ~0.6s on the 63-genome
  test file, cutting the bgc run from ~10.7s to ~4.9s wall. Output is
  identical for all bundled rule systems.

  load_rules now collects once and parses each unique rule string once
  (previously the whole plan, Lark parse included, ran four times), and the
  parser is cached per process. Rule strings stay as a String column rather
  than pl.Object.

  Column parsers are now a readable table (ID_PARSERS, renamed from
  ID_EXPR_DICT) of named parsers, with SUFFIX_PARSERS and DEFAULT_PARSER as
  fallbacks so unknown database columns are still searched. Uppercasing and
  "EC:" handling happen once in _match_key.

  Fixes:
  - pfam_hits/pfam_id and cazy_hits never matched rules: str.extract_all
    returns the whole match, ignoring capture groups.
  - from_rules mutated the shared BACKUP_GROUPBY_COLUMNS default, so later
    calls in the same process lost topic_ecosystem as a backup group column.


- Read mapping files fast and keep annotations lazy ([549a10c](https://github.com/BortonWrightonLabs/dram-rules/commit/549a10c707358ef7afb3c2c043e7ae295f820a0d))

  - Read mapping sample columns as Float64 with types inferred from the
    first 10k rows instead of the whole file (58 s of a 77 s run).
  - Keep only non-zero sample abundances; join by-genome mappings on
    genome instead of copying abundances onto every gene.
  - Scan annotations lazily; Rows.df collects them on first use, so runs
    whose rules never read rows never load them.
  - Move mapping loading into processing.load_mapping; add scan_tsv.

  Big annotations + mapping: 1:20 -> 0:17, peak RSS 14.5 -> 4.3 GB.
  By-genome mapping: OOM-killed at 40.9 GB -> 0:14, 4.0 GB.


- Sheets whose rules read rows share one in-memory copy of the annotations ([825b315](https://github.com/BortonWrightonLabs/dram-rules/commit/825b3159a2e431df8fd6c1de2fe812a0a252a906))

  Before, each sheet whose rules read annotation rows (tax(), count_rows,
  filters, also through aliases) read the whole annotations file again. Now the
  CLI collects the annotations once, after building the Hits, and only when some
  sheet's rule reads rows (CompiledRules.reads_rows). Visualize, traits, the
  sample level and summarize all use that copy.

  The per-sample join with a mapping file is still rebuilt for each sheet, from
  memory: it has a row per gene per sample, so holding it for the whole run could
  cost more memory than rebuilding it.

  On raw-anno-63-plus-with-taxa.tsv:
  - --viz --ecos ag,bgc,eng_sys,gut --traits: 32.4 s, 6.3 GB -> 30.4 s, 3.5 GB peak
  - --viz --ecos gut --traits --sum (7 sheets): 104-106 s, 4.0-5.1 GB -> 100.5-101 s, 3.5 GB
  - --viz --ecos ag (no rule reads rows): unchanged, 5.8 s, 2.4 GB
  All output tables are identical.

  Also adds a test for get_val_cols' multiple-value-column error; the inserted
  lines put it in the diff, so the coverage gate now checks it.


- Summarize Gene ID rules from the Hits at once ([b2efc42](https://github.com/BortonWrightonLabs/dram-rules/commit/b2efc42185277d42b7a66c0548e4ab5681e179ce))

  At the gene level, a rule that is one Gene ID or Gene IDs joined by
  `|` holds for exactly the genes carrying one of them. Its Gene Counts
  and Gene Abundance now come from the Hits in one pass, not from the
  Evaluator gene by gene. Every built-in topic rule has this form:
  summarizing them on 2,093 genomes and 56 samples went from 348 s to
  18 s, with identical tables.



### Refactor

- Remove dead dashboard and pipeline code ([e4cbac0](https://github.com/BortonWrightonLabs/dram-rules/commit/e4cbac01a52a9a71d7c70a07921ad3ff46dcdf4d))

  Drop the hidden Sort By widget and its options, the unused x_cols path of
  heatmap(), unused parameters of join_present_map_df_to_mapping_df, and
  build_tax_tree_selected_recurse (the dashboard already selects every node
  by default).


- Review cleanups ([7c818b7](https://github.com/BortonWrightonLabs/dram-rules/commit/7c818b7d2afb3b5a34368f85b29a5803f96cd015))

  - One sample_abundances() helper builds the long non-zero abundance table
    for both the hit join and the per-sample annotation rows.
  - Rename get_sorted_dfs -> sort_rows and the save loop's sample_col -> y_col.
  - The --label_column CLI test also checks the heatmap is written.


- One Rule Sheet loader resolves label, alias and Group columns ([77a29c7](https://github.com/BortonWrightonLabs/dram-rules/commit/77a29c761b36892ea8bd0d7ae918fcb94ed769fd))

  CompiledRules.from_rules looks up the label, alias and Group columns with
  their backups for every kind of sheet and checks the column overrides.
  Summarize Sheets now read aliases from an aliases or parent column, and a
  sheet without a Group column fails when it loads. long_name copies the
  label after whitespace is stripped.


- Hits loads the annotations once and evaluates every level ([417791f](https://github.com/BortonWrightonLabs/dram-rules/commit/417791f9010a7a383068eaeba32585c1853fe2ff))

  Hits.load owns the genome column lookup, the Hits build for every sheet,
  tRNA rows, the in-memory copy for rules that read rows and the mapping
  joins; hits.evaluate(sheet, level) is all a refinement calls. tRNA rows
  now feed every refinement, never the Meta or taxonomy rows.


- Summarize() returns each Summary Collection without click ([ccc35dd](https://github.com/BortonWrightonLabs/dram-rules/commit/ccc35dd372b593288b3b95c946e9aeca26287d56))

  make_summarize.summarize(collections, hits) builds every collection's
  table; write_collection only writes. Summarize tests call it directly,
  and the evaluate-failure test uses a sheet that really fails.


- Rename the rule-function Group type to GeneSet ([2dc8ab1](https://github.com/BortonWrightonLabs/dram-rules/commit/2dc8ab161f08c91974763c07687b0706563aa6e4))

  "Group" means the heatmap grouping of rules (GLOSSARY.md); the argument kind for a bracketed list of rule parts is a Gene Set. Rule-function authors now write `genes: GeneSet`, and the built-ins percent and at_least take `genes`. No alias for the old name: no custom functions exist outside the package yet.


- Draw saved heatmaps without the Dashboard ([5b27d5d](https://github.com/BortonWrightonLabs/dram-rules/commit/5b27d5db9abe7c56de10681be9bdd0ad3379b5a5))

  What each heatmap shows (its rows, filters, colour column and range)
  is now worked out by dram_rules.heatmaps, which imports no plotting
  library. write_heatmaps draws every saved heatmap from it directly, so
  saving no longer drives the Dashboard's widgets, and the Dashboard
  reads its widgets into a View and draws the same heatmaps. A later
  renderer can reuse the step.

  Two visible changes:
  - Saved heatmaps have the sheet's title (e.g. DRAM GUT VISUALIZATION)
    as their page title, not DRAM Product Visualization for every sheet.
  - Opening the live dashboard no longer rewrites the run's
    heatmap_genome_presence_coverage.html; Download Heatmap still saves.


- The CLI, not Hits.load, names the --fasta_column flag ([2c1a7c7](https://github.com/BortonWrightonLabs/dram-rules/commit/2c1a7c7c80c566b6c4a5cc016c3fcd234f376077))

  Hits.load raises FastaColumnError, a ValueError, for a named column the
  annotations lack, with no CLI flag in its message. The CLI turns it into
  click's BadParameter for --fasta_column:

      Invalid value for '--fasta_column': the annotations have no contig column



#### Internal

Changes to code most users don't run directly; no change to how dram-rules is used.

- Give evaluation results a shape ([c2e7c5c](https://github.com/BortonWrightonLabs/dram-rules/commit/c2e7c5c9acc6c82d328e64ccc7672884659ebc38))

  Evaluation now returns RuleResults: one frame per Group, plus each
  Group's value column (Presence or Coverage, or gene_count at the gene
  level) and the abundance column. The heatmap, write_tables and
  summarize read those names instead of probing frames for them, so
  get_val_cols is gone.

  A genome's Completeness and Contamination are no longer a fake "Meta"
  Group among the results; visualize passes them to the Dashboard as
  `meta`. A user Group named Meta no longer collides with them.


- One path for Gene Counts and Gene Abundance ([3480436](https://github.com/BortonWrightonLabs/dram-rules/commit/3480436b66f698e9516c110fad40122ca16680b2))

  Derived Summarize Sheets counted their Gene IDs and summed their
  Gene Abundance with their own code. They now evaluate each Gene ID as
  a rule, which the gene-level fast path counts as quickly, and share
  gene_columns with summarize_sheet for the Gene Count and Gene
  Abundance columns.



### Testing

- Pin Sample Abundance summed once per Hit ([b7d714c](https://github.com/BortonWrightonLabs/dram-rules/commit/b7d714ca3f657f4998a76443b7bfe1a1be8b6ed7))

  A gene with two of a rule's Gene IDs counts twice, and a per-genome
  mapping gives every gene the genome's abundance (ADR 0003).



### Build

- Pixi tasks, macOS platforms, dependency bounds; fix README commands ([f46ead1](https://github.com/BortonWrightonLabs/dram-rules/commit/f46ead126fc0cf181e49d02fcbf19c530be2e212))

  - pixi tasks: `pixi run test`, `pixi run lint` (dev environment) and
    `pixi run viz` for the dram_viz command
  - add osx-arm64 and osx-64 to the pixi platforms (pixi.lock updated)
  - lower bounds for pyarrow and lark, which had none
  - drop the Python 3.15 classifier, which requires-python excludes
  - README: `python -m dram_viz` doesn't exist; use `dram_viz` (or
    `python -m dram_rules`), and `--output_dir`, not `--outdir`. Add pixi
    development instructions and a note on running another checkout.
  - README rules section: document rule_options coverage/include_when in
    place of path_steps/path_subunits, link the rule functions spec, and
    fix the rules file path


- Pixi task to install pre-commit hooks; move agent ignores to global ([9b8965f](https://github.com/BortonWrightonLabs/dram-rules/commit/9b8965f46235ebc24cfce68f3de68b7c8516e57a))


- Bump the actions group across 1 directory with 2 updates ([#79](https://github.com/BortonWrightonLabs/dram-rules/pull/79)) ([766f62b](https://github.com/BortonWrightonLabs/dram-rules/commit/766f62b0aa910c2e10962d8c7e86fbf4be2c96ad))

  Bumps the actions group with 2 updates in the / directory: [actions/checkout](https://github.com/actions/checkout) and [actions/setup-python](https://github.com/actions/setup-python).


  Updates `actions/checkout` from 4 to 7
  - [Release notes](https://github.com/actions/checkout/releases)
  - [Changelog](https://github.com/actions/checkout/blob/main/CHANGELOG.md)
  - [Commits](https://github.com/actions/checkout/compare/v4...v7)

  Updates `actions/setup-python` from 5 to 7
  - [Release notes](https://github.com/actions/setup-python/releases)
  - [Commits](https://github.com/actions/setup-python/compare/v5...v7)

  ---
  updated-dependencies:
  - dependency-name: actions/checkout
    dependency-version: '7'
    dependency-type: direct:production
    update-type: version-update:semver-major
    dependency-group: actions
  - dependency-name: actions/setup-python
    dependency-version: '7'
    dependency-type: direct:production
    update-type: version-update:semver-major
    dependency-group: actions
  ...

  Signed-off-by: dependabot[bot] <support@github.com>


- Rename the package to dram-rules ([1f667da](https://github.com/BortonWrightonLabs/dram-rules/commit/1f667da262bbf9b3dd6aa4e70266f461721b6fcd))

  The repository, import package and command were already dram-rules; the
  distribution was still dram_viz. pip and conda now install it as dram-rules.
  The dram_viz and dram.viz commands still work. An environment with the old
  dram-viz package should remove it first: both install those commands.



### Miscellaneous Tasks

- Gitignore local agent-skill docs and issue tracker ([b8218cb](https://github.com/BortonWrightonLabs/dram-rules/commit/b8218cb902e5bf420881b921ca861996437788f9))


- Measure coverage of the dram_rules package ([3e76945](https://github.com/BortonWrightonLabs/dram-rules/commit/3e76945db7533d614390490802e23aa419a5f3fb))

  --cov=dram_viz named the distribution, not the importable package, so
  coverage recorded no files.


- Ruff 0.17.5 everywhere, coverage of changed lines, networkx for golden checks ([6c0d958](https://github.com/BortonWrightonLabs/dram-rules/commit/6c0d958d82372d092b47029dc5585d884bc35870))

  - Bump ruff in pre-commit to v0.17.5 and pin the dev env to the same
    version, so local lint matches CI. Fix the 13 errors the newer ruff
    found (implicit Optional, dict() calls); no behaviour change.
  - CI and `pixi run -e dev cover` fail when a line changed since main never
    runs in a test (diff-cover, --fail-under=100). Tests for the uncovered
    lines: a NULL tRNA file, rules left out by include_when in summarize,
    and evaluate's error paths.
  - networkx in the dev env, so DRAM2's distill runs for golden checks.


- Pre-commit rejects workstation home-folder paths in files and commit messages ([8a86d32](https://github.com/BortonWrightonLabs/dram-rules/commit/8a86d32b24c020a37ccb2e79869d0de5439d2d2d))

  Two local pygrep hooks match paths under a user's home folder (Linux home or
  macOS Users): one over staged text files, one at the commit-msg stage.
  default_install_hook_types now includes commit-msg, so pre-commit install sets
  up both; existing clones need to run it again.


- Require Conventional Commit PR titles and add git-cliff config ([#73](https://github.com/BortonWrightonLabs/dram-rules/pull/73)) ([4bf906d](https://github.com/BortonWrightonLabs/dram-rules/commit/4bf906d7ea31a48bcd4b6cdf3cbc827ec59b7fdb))

  Squash merges into main take their title from the PR title (or the single
  commit's title), so the pr-title workflow checks both. cliff.toml groups the
  changelog by conventional type and renders each commit body from the raw
  message, so paragraphs starting `Word:` (e.g. "Tests:") no longer cut the body
  short.


- Changelog sections in parser order, internal fixes apart, unreleased fixes left out ([#76](https://github.com/BortonWrightonLabs/dram-rules/pull/76)) ([81941a1](https://github.com/BortonWrightonLabs/dram-rules/commit/81941a18ec8cfcfc2c7ce2d78fb1ce5817f1a8e8))

  cliff.toml (needs git-cliff 2.14.1+ for commit_groups):
  - Sections follow commit_parsers order (commit_groups) instead of A-Z, so
    Features, Bug Fixes and Rules come first. A Rules parser for the older
    `rules:` commits puts them after Bug Fixes.
  - `style:` commits are skipped; git-cliff also skips commits listed in
    .git-blame-ignore-revs.
  - `fix(internal):` (any type scoped internal) goes under an Internal
    subheading of its section.
  - A commit with a `Fixes: <sha>` trailer naming a commit in the same
    release is left out: users never saw that bug.

  README: the commit conventions above, under Development Installation.


- Split pre-commit from the tests; skip the tests for non-code changes ([#77](https://github.com/BortonWrightonLabs/dram-rules/pull/77)) ([e999c98](https://github.com/BortonWrightonLabs/dram-rules/commit/e999c98b92d9a1b0a629a13efefea5fd7e938d71))

  ci.yaml ran pre-commit and the tests in one job. Now:
  - pre-commit.yml runs pre-commit on every PR and push to main. It
    installs only pre-commit: every hook brings its own environment.
  - tests.yml (renamed from ci.yaml) runs pytest, changed-line coverage
    and the coverage uploads, with paths-ignore for markdown, docs/,
    LICENSE, cliff.toml, .pre-commit-config.yaml and the pr-title and
    pre-commit workflows. Nothing the tests run reads those (pytest runs
    tests/ only).

  The ignore list is an exclude list: a non-code path missing from it only
  runs the tests, it never skips them for code. Neither check is required
  (main's ruleset requires only conventional-title); a workflow skipped by
  paths-ignore leaves its checks pending, so the comment in tests.yml says
  to switch to a job-level filter if `test` becomes required.


- Drop the Codecov upload; Dependabot for GitHub Actions ([#78](https://github.com/BortonWrightonLabs/dram-rules/pull/78)) ([0ffe8ea](https://github.com/BortonWrightonLabs/dram-rules/commit/0ffe8ea5a71f9c6b7686b4cc4b7577aa9820aa1e))

  The Codecov upload never worked: codecov-action v3's tokenless uploads
  were rejected on every run ("error fetching the storage URL", hidden
  because a failed upload doesn't fail the job), and v7 with OIDC got
  "Repository not found", since dram-rules isn't set up on codecov.io.
  Nothing used it: diff-cover fails CI on untested changed lines, and
  pytest-coverage-comment posts the coverage on each PR. v3 also ran on a
  runtime GitHub Actions no longer supports (actionlint: "runner too old").

  - tests.yml: the Codecov step is removed. A permissions block limits
    the job's token to what it uses, contents: read (checkout) and
    pull-requests: write (pytest-coverage-comment), instead of the repo's
    default write-all.
  - dependabot.yml: one grouped PR a week bumps the actions in
    .github/workflows, as in DRAM, so runtime deprecations like v3's
    arrive as a PR instead of a warning someone has to notice.


- Update ci and git cliff to allow rules type ([0c0dc26](https://github.com/BortonWrightonLabs/dram-rules/commit/0c0dc26eac74b49ed6a9998c655127bab7760784))


- Drop the PR title check ([cf02566](https://github.com/BortonWrightonLabs/dram-rules/commit/cf02566c942642784fa92bb0b5ddfd482097d685))

  PRs land with merge commits, so the changelog reads the branch's commits, not the PR title. Commits without a conventional message (version bumps, lint fixes) are left out of the changelog on purpose, so they aren't checked either.



### Package

- Migrate rule parser to inside repo ([1318e83](https://github.com/BortonWrightonLabs/dram-rules/commit/1318e836dadb28737696a2d7ed2747b09d568389))

  rule parser was a subtree from another repo, now it is just a
  subdirectory, with the intention of renaming this repo
  something like dram-rules or something and having the
  option to produce vizusualization from the rules
  but also produce other rule parsing things


- Restructure package for conda and submodule usage ([799b9c8](https://github.com/BortonWrightonLabs/dram-rules/commit/799b9c8e78262ff9cd9e084123249d4d5eb4ce16))


- Update and lint common rules ([043337a](https://github.com/BortonWrightonLabs/dram-rules/commit/043337a7868ed67ee10e2f557768af9c0870f96f))


- Oct 21 rules update ([108c09b](https://github.com/BortonWrightonLabs/dram-rules/commit/108c09be4213f34657be9d48165c0b1506eaa5c8))


- Update rules ([51c2e2b](https://github.com/BortonWrightonLabs/dram-rules/commit/51c2e2bfb54146aef17935bc9aa4c2fd7eebf1f3))



<!-- generated by git-cliff -->
