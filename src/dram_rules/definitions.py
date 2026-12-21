from __future__ import annotations

from pathlib import Path

# Standard library only: DRAM imports this module in containers without
# dram-rules' dependencies (its column ordering keeps Sample Columns last).

# Annotations columns headed `sample:<name>` hold one Sample's abundances.
SAMPLE_COLUMN_PREFIX = "sample:"
COMMON_RULES = Path(__file__).parent / "data/rules_common.tsv"
DEFAULT_LABEL_COLUMN = "name"
BACKUP_LABEL_COLUMNS = ["label", "gene_id"]
DEFAULT_ALIAS_COLUMN = "alias"
BACKUP_ALIAS_COLUMNS = ["aliases", "parent"]
DEFAULT_FASTA_COLUMN = "input_fasta"
BACKUP_FASTA_COLUMNS = ["fasta", "sample"]
DEFAULT_GROUPBY_COLUMN = "group"
BACKUP_GROUPBY_COLUMNS = ["topic_ecosystem", "module"]
# A rule's Rule Tier: one uppercase letter, A most trusted; empty is not rated.
TIER_COLUMN = "tier"
# Output folders, named as DRAM publishes them: tables (and the summaries) go
# under SUMMARIZE/, heatmaps under VISUALIZE/, each in its sheet's folder.
SUMMARIZE_DIR = "SUMMARIZE"
VISUALIZE_DIR = "VISUALIZE"
TRAITS_DIR = "TRAITS"

# regex portion not used right now, but could be useful in the future
# captures in named pandas columns that remove the prefix string (e.g. "d__")
TAXONOMY_RANKS_REGEX = {
    "domain": r"(?:;?d__)(?P<domain>.*?)",
    "phylum": r"(?:;?p__)(?P<phylum>.*?)",
    "class": r"(?:;?c__)(?P<class>.*?)",
    "order": r"(?:;?o__)(?P<order>.*?)",
    "family": r"(?:;?f__)(?P<family>.*?)",
    "genus": r"(?:;?g__)(?P<genus>.*?)",
    "species": r"(?:;?s__)(?P<species>.*)",
}
