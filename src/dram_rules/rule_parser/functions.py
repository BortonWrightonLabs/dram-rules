"""Compatibility imports for callers using the original built-in function path."""

from dram_rules import rules_api

globals().update(
    (entry.name, entry.fn)
    for entry in rules_api.default_functions
    if entry.fn.__module__ == rules_api.__name__
)
