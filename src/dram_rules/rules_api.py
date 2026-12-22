"""Public API for writing rule functions, and for reading Gene IDs as dram-rules does.

Built-in rule functions and user functions (loaded with ``--functions FILE``)
are written the same way: a Python function decorated with ``@rule_function``,
with a type hint on every parameter and on the return value. The hints decide
how each rule argument is read and what the function may be used for. See
docs/custom_rule_functions.md for a guide, and docs/rules_parser.md for the rule language.

``parse_ids``, ``match_key`` and ``id_columns`` read Gene IDs from annotations
without a rule, such as in a DRAM Hook; ``split_on`` and ``find_all`` build a
parser for a column ``parse_ids`` doesn't know, and ``@id_parser`` in a
``--functions`` file makes Refine use one.

Example::

    from dram_rules.rules_api import GeneSet, PerSample, rule_function


    @rule_function
    def majority(genes: GeneSet) -> PerSample:
        return genes.present.mean(axis=1) > 0.5
"""

from __future__ import annotations

import difflib
import enum
import functools
import importlib.util
import inspect
import operator
import types
import typing
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from contextvars import ContextVar
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import numpy as np
import polars as pl

from dram_rules.definitions import (
    BACKUP_GROUPBY_COLUMNS,
    COMMON_RULES,
    DEFAULT_LABEL_COLUMN,
    SAMPLE_COLUMN_PREFIX,
)
from dram_rules.rule_parser import Expr

__all__ = [
    "ArgKind",
    "Column",
    "CompiledRules",
    "FunctionRegistry",
    "GeneSet",
    "GeneSetGenes",
    "Genes",
    "Hits",
    "Op",
    "PerSample",
    "RowFilter",
    "Rows",
    "RuleError",
    "RuleFunction",
    "RuleFunctionError",
    "RuleResults",
    "ValueKind",
    "default_functions",
    "find_all",
    "id_columns",
    "id_parser",
    "match_key",
    "parse_ids",
    "rule_function",
    "split_on",
]

# An EC number, partial ("3.2.1.-") or preliminary ("4.2.2.n1") included.
EC_DIGITS = r"\d+\.[\d\-]+\.[\d\-]+\.n?[\d\-]+"
EC_NUMBER = rf"EC:{EC_DIGITS}"
PFAM = r"PF\d{5}"

# Annotation columns that never hold rule identifiers, so they are not searched,
# and a `column@id` naming one is an error.
NON_ID_ANNOTATION_COLUMNS = {
    "query_id",
    "genome",
    "scaffold",
    "contig",
    "scaffold_length",
    "gene_number",
    "start_position",
    "stop_position",
    "strandedness",
    "rank",
    "heme_regulatory_motif_count",
}


class RuleError(Exception):
    """A problem with a rule, found while loading or evaluating rule sheets."""


class RuleFunctionError(RuleError):
    """A problem with the definition of a rule function."""


# ---------------------------------------------------------------------------
# Type hints for parameters and return values
# ---------------------------------------------------------------------------


class PerSample:
    """One value per sample: a numpy array of shape ``(n_samples,)``, holding
    hit counts or True/False. As an argument, a sub-rule evaluated per sample."""


class Genes:
    """The genes that made a rule hold: rows of a `GeneSetGenes`' ``genes``, all
    its columns kept. The rule holds for the samples that have any, and only
    these genes count towards its abundance and Gene IDs."""


class RowFilter:
    """True/False per annotation row: a boolean ``pl.Expr``. Functions returning
    it must be named ``filter_...`` and can only be used before ``->``."""


class Column(str):
    """The name of an annotation column (passed as a plain ``str``). A rule
    that needs a column the annotations don't have is left out of the run
    (or, inside `a | b`, that part is dropped), so the function never sees a
    missing column."""


@dataclass(frozen=True)
class Op:
    """A comparison operator from a rule (``>=``, ``>``, ``<=``, ``<``, ``==``,
    ``!=``). Call it like a function: ``op(values, threshold)``. Works on numpy
    arrays and Polars expressions."""

    symbol: str

    def __post_init__(self):
        if self.symbol not in _OPERATORS:
            raise RuleError(
                f"Unknown comparison operator {self.symbol!r};"
                f" expected one of {' '.join(_OPERATORS)}"
            )

    def __call__(self, left, right):
        return _OPERATORS[self.symbol](left, right)

    def __str__(self) -> str:
        return self.symbol


_OPERATORS: dict[str, Callable[[Any, Any], Any]] = {
    ">=": operator.ge,
    ">": operator.gt,
    "<=": operator.le,
    "<": operator.lt,
    "==": operator.eq,
    "!=": operator.ne,
}


@dataclass(frozen=True, eq=False)
class GeneSet:
    """The parts of a gene set such as ``(a, b, c)`` or ``(a | b | c)``.

    Attributes:
        counts: ``(n_samples, n_parts)`` hit counts. A compound part like
            ``(x & y)`` is 1 or 0.
        labels: text of each part, for messages.
    """

    counts: np.ndarray
    labels: tuple[str, ...]

    @property
    def present(self) -> np.ndarray:
        """``(n_samples, n_parts)`` True where the part is present."""
        return self.counts > 0


@dataclass(frozen=True, eq=False)
class GeneSetGenes:
    """Which genes hold each part of a gene set, for functions that ask where the
    genes are. Each part is tested on one gene, as if in ``{...}``.

    Attributes:
        genes: one row per gene and part it holds: the sample column, `genome`,
            `query_id`, `part`, the part's index in `labels`, and `hits`, the
            Gene IDs that made the gene hold it.
        labels: text of each part, for messages.
    """

    genes: pl.DataFrame
    labels: tuple[str, ...]


@dataclass(eq=False)
class Rows:
    """The annotation rows a function summarizes: all rows, or the rows left
    after the row filters before ``->``. Filled in automatically: a parameter
    hinted ``Rows`` is not a rule argument.

    Attributes:
        source: the annotation rows, possibly lazy.
        sample_col: name of the sample column in ``df``.
        samples: sample names, in output order.
    """

    source: pl.DataFrame | pl.LazyFrame
    sample_col: str
    samples: list[str]

    @functools.cached_property
    def df(self) -> pl.DataFrame:
        """The annotation rows, collected on first use and then kept, so runs
        whose rules never read rows never load them."""
        return self.source.lazy().collect()

    def per_sample(self, agg: pl.Expr, fill: Any = 0) -> np.ndarray:
        """Aggregate ``agg`` over each sample's rows. Returns an array in
        ``samples`` order. Samples with no rows (or a null result) get ``fill``,
        e.g. ``rows.per_sample(pl.len(), fill=0)`` counts rows per sample."""
        values = self.df.group_by(self.sample_col).agg(agg.alias("_value"))
        samples = pl.Series(
            self.sample_col, self.samples, dtype=self.df.schema[self.sample_col]
        )
        return (
            samples.to_frame()
            .join(values, on=self.sample_col, how="left", maintain_order="left")
            .get_column("_value")
            .fill_null(fill)
            .to_numpy()
        )

    def filter(self, predicate: pl.Expr) -> Rows:
        """The rows where `predicate` (a row filter) is true."""
        return Rows(self.df.filter(predicate), self.sample_col, self.samples)


# ---------------------------------------------------------------------------
# Function definitions
# ---------------------------------------------------------------------------


class ValueKind(enum.Enum):
    """What a rule expression evaluates to."""

    PER_SAMPLE = "per-sample value"
    ROW_FILTER = "row filter"


class ArgKind(enum.Enum):
    """How a rule argument is read, from its parameter's type hint."""

    INT = "integer"
    FLOAT = "number"
    BOOL = "true/false"
    STR = "text"
    CHOICE = "choice"
    COLUMN = "column name"
    OP = "comparison operator"
    PER_SAMPLE = "per-sample value"
    GENE_SET = "gene set"
    GENE_SET_GENES = "gene set, each part tested on one gene"
    ROW_FILTER = "row filter"

    @property
    def is_expression(self) -> bool:
        """True for arguments that are sub-rules rather than literals."""
        return self in _EXPRESSION_KINDS


_EXPRESSION_KINDS = {
    ArgKind.PER_SAMPLE,
    ArgKind.GENE_SET,
    ArgKind.GENE_SET_GENES,
    ArgKind.ROW_FILTER,
}

_HINT_KINDS = {
    int: ArgKind.INT,
    float: ArgKind.FLOAT,
    bool: ArgKind.BOOL,
    str: ArgKind.STR,
    Column: ArgKind.COLUMN,
    Op: ArgKind.OP,
    PerSample: ArgKind.PER_SAMPLE,
    GeneSet: ArgKind.GENE_SET,
    GeneSetGenes: ArgKind.GENE_SET_GENES,
    RowFilter: ArgKind.ROW_FILTER,
}

# The return hint decides where a function can be used in a rule.
_RETURN_KINDS = {
    PerSample: ValueKind.PER_SAMPLE,
    Genes: ValueKind.PER_SAMPLE,
    RowFilter: ValueKind.ROW_FILTER,
}

# Names that are part of the rule language, not functions.
RESERVED_NAMES = {"not"}

REQUIRED = inspect.Parameter.empty


@dataclass(frozen=True)
class Param:
    """One rule argument of a function."""

    name: str
    kind: ArgKind
    choices: tuple[str, ...] = ()
    default: Any = REQUIRED
    variadic: bool = False
    keyword_only: bool = False

    @property
    def required(self) -> bool:
        return self.default is REQUIRED and not self.variadic

    def describe(self) -> str:
        kind = self.kind.value
        if self.choices:
            words = "|".join(self.choices)
            kind = (
                f"{kind} or {words}" if self.kind is ArgKind.INT else f"one of {words}"
            )
        prefix = "*" if self.variadic else ""
        default = "" if self.default is REQUIRED else f" = {self.default}"
        return f"{prefix}{self.name}: {kind}{default}"


@dataclass(frozen=True, eq=False)
class RuleFunction:
    """A function usable in rules, built from a ``@rule_function`` definition."""

    name: str
    fn: Callable[..., Any]
    params: tuple[
        Param, ...
    ]  # rule arguments, in order (the `Rows` parameter excluded)
    rows_param: str | None  # name of the `Rows` parameter, if any
    returns: ValueKind  # from the return hint
    source: str  # "file:line", for messages
    # How to pass arguments to `fn`: these go positionally, a `*args` parameter
    # (if any) is expanded, and everything else goes by keyword.
    _positional: tuple[str, ...]
    _varargs: str | None
    # Columns the function reads without a `Column` argument naming them.
    needs_columns: tuple[str, ...] = ()
    returns_genes: bool = False  # the return hint is `Genes`

    @property
    def needs_evaluation_context(self) -> bool:
        return self.rows_param is not None or any(
            p.kind.is_expression and p.kind is not ArgKind.ROW_FILTER
            for p in self.params
        )

    def __call__(self, values: dict[str, Any]) -> Any:
        """Call the Python function with argument values by parameter name
        (a tuple for `*args`)."""
        args = [values[name] for name in self._positional]
        if self._varargs:
            args.extend(values[self._varargs])
        skip = {*self._positional, self._varargs}
        return self.fn(*args, **{k: v for k, v in values.items() if k not in skip})

    def signature(self) -> str:
        args = ", ".join(p.describe() for p in self.params)
        return f"{self.name}({args}) -> {self.returns.value}"


def rule_function(
    fn: Callable | None = None,
    *,
    name: str | None = None,
    needs_columns: Iterable[str] = (),
):
    """Make a Python function usable in rules.

    Use as ``@rule_function`` or ``@rule_function(name="rule_name")``.
    ``needs_columns`` names annotation columns the function reads without a
    `Column` argument (such as ``tax`` reading ``taxonomy``): without them, the
    rules that call it are left out, as with a missing `Column` argument. This is
    the one place every rule function is registered: into the registry of the
    ``--functions`` file being loaded, or else into `default_functions` (the
    built-ins, and functions in modules imported normally).

    The function itself is returned unchanged (no wrapper, so it keeps its
    name, docstring and signature) and can still be called directly in tests.
    """

    def decorate(func: Callable) -> Callable:
        function = _build_rule_function(
            func, name or func.__name__, tuple(needs_columns)
        )
        _registering_into.get().add(function)
        return func

    return decorate(fn) if fn is not None else decorate


@dataclass(frozen=True, eq=False)
class IdParser:
    """A user's parser for one annotation column, from ``@id_parser``."""

    column: str
    fn: Callable[[str], pl.Expr]
    source: str  # "file:line", for messages


def id_parser(column: str):
    """Make a Python function the parser of annotation column `column`.

    Use as ``@id_parser("mydb_id")``. The function takes the column's name and
    returns an expression giving a list of ids per cell (see `parse_ids`). It is
    registered where `rule_function` registers, and returned unchanged.
    """
    # Where the column is named, not where the function is defined: every
    # `split_on(...)` parser is defined on the same line of this file.
    caller = inspect.currentframe().f_back
    source = f"{caller.f_code.co_filename}:{caller.f_lineno}"
    if not isinstance(column, str):
        raise RuleFunctionError(
            f'{source}: @id_parser needs the column it reads: @id_parser("mydb_id")'
        )

    def decorate(func: Callable[[str], pl.Expr]) -> Callable[[str], pl.Expr]:
        _registering_into.get().add_parser(_build_id_parser(func, column, source))
        return func

    return decorate


def _build_id_parser(
    func: Callable[[str], pl.Expr], column: str, source: str
) -> IdParser:
    where = f"{source}: ID parser for '{column}'"
    # Replacing a built-in parser would change the built-in sheets' results.
    if column in ID_PARSERS:
        raise RuleFunctionError(f"{where}: dram-rules already reads '{column}'")
    if not id_columns([column]):
        raise RuleFunctionError(f"{where}: that column is never searched for Gene IDs")
    # Try it on an empty column, so a mistake names the parser, not a query plan.
    try:
        ids = func(column)
        if not isinstance(ids, pl.Expr):
            raise TypeError(f"must return a Polars expression, not {ids!r}")
        empty = pl.DataFrame(schema={column: pl.String}).select(ids.alias(column))
        if empty.schema[column] != pl.List(pl.String):
            raise TypeError(
                f"must give a list of text per cell, not {empty.schema[column]}"
            )
        # `implode()` and the like would give every gene the whole column's ids.
        if empty.height:
            raise ValueError("must give a list per cell, not one for the whole column")
    except Exception as e:
        raise RuleFunctionError(f"{where}: {e}") from e
    return IdParser(column, func, source)


def _source(func: Callable) -> str:
    try:
        file = inspect.getsourcefile(func) or "?"
        return f"{file}:{func.__code__.co_firstlineno}"
    except (TypeError, AttributeError):
        return repr(func)


def _build_rule_function(
    func: Callable, name: str, needs_columns: tuple[str, ...] = ()
) -> RuleFunction:
    where = f"{_source(func)}: rule function '{name}'"
    if name in RESERVED_NAMES:
        raise RuleFunctionError(
            f"{where}: '{name}' is part of the rule language, not a function"
        )
    try:
        hints = typing.get_type_hints(func)
    except Exception as e:
        raise RuleFunctionError(f"{where}: can't read its type hints: {e}") from e

    params: list[Param] = []
    rows_param = varargs = None
    positional: list[str] = []
    signature = inspect.signature(func).parameters.values()
    has_varargs = any(p.kind is inspect.Parameter.VAR_POSITIONAL for p in signature)
    for p in signature:
        if p.kind is inspect.Parameter.VAR_KEYWORD:
            raise RuleFunctionError(f"{where}: **{p.name} isn't supported")
        if p.name not in hints:
            raise RuleFunctionError(f"{where}: parameter '{p.name}' needs a type hint")
        # Parameters before a `*args` must be passed positionally; the rest by keyword.
        if p.kind is inspect.Parameter.VAR_POSITIONAL:
            varargs = p.name
        elif p.kind is inspect.Parameter.POSITIONAL_ONLY or (
            has_varargs and p.kind is inspect.Parameter.POSITIONAL_OR_KEYWORD
        ):
            positional.append(p.name)
        if hints[p.name] is Rows:
            if rows_param or p.kind is inspect.Parameter.VAR_POSITIONAL:
                raise RuleFunctionError(
                    f"{where}: only one plain 'Rows' parameter is allowed"
                )
            rows_param = p.name
            continue
        params.append(_param(p, hints[p.name], where))

    returns = _RETURN_KINDS.get(hints.get("return"))
    if returns is None:
        raise RuleFunctionError(
            f"{where}: return type hint must be PerSample, Genes or RowFilter"
        )
    # The `filter_` prefix lets readers of a rule sheet see which calls are row
    # filters, so it must agree with the return hint.
    is_filter = returns is ValueKind.ROW_FILTER
    if name.startswith("filter_") != is_filter:
        raise RuleFunctionError(
            f"{where}: functions returning RowFilter must be named 'filter_...',"
            " and only those may be"
            + (f" (rename it to 'filter_{name}')" if is_filter else "")
        )
    return RuleFunction(
        name,
        func,
        tuple(params),
        rows_param,
        returns,
        _source(func),
        tuple(positional),
        varargs,
        needs_columns,
        hints["return"] is Genes,
    )


def _param(p: inspect.Parameter, hint: Any, where: str) -> Param:
    default = p.default
    variadic = p.kind is inspect.Parameter.VAR_POSITIONAL
    keyword_only = p.kind is inspect.Parameter.KEYWORD_ONLY
    kind = ArgKind.CHOICE
    if typing.get_origin(hint) in (typing.Union, types.UnionType):
        number, *words = typing.get_args(hint)
        if number is int and len(words) == 1 and typing.get_origin(words[0]) is Literal:
            kind, hint = ArgKind.INT, words[0]
    if typing.get_origin(hint) is Literal:
        choices = typing.get_args(hint)
        if not all(isinstance(c, str) for c in choices):
            raise RuleFunctionError(
                f"{where}: Literal choices for '{p.name}' must be strings"
            )
        return Param(p.name, kind, tuple(choices), default, variadic, keyword_only)
    if hint in _HINT_KINDS:
        kind = _HINT_KINDS[hint]
    else:
        supported = (
            ", ".join(sorted(h.__name__ for h in _HINT_KINDS))
            + ", Literal[...], int | Literal[...], Rows"
        )
        raise RuleFunctionError(
            f"{where}: unsupported type hint for '{p.name}': {hint!r}. Use one of: {supported}"
        )
    if kind.is_expression and default is not REQUIRED:
        raise RuleFunctionError(
            f"{where}: '{p.name}' is a sub-rule and can't have a default"
        )
    return Param(p.name, kind, (), default, variadic, keyword_only)


# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------


class FunctionRegistry:
    """The functions available to rules, by name, and users' ID parsers."""

    def __init__(self, functions: Iterable[RuleFunction] = ()):
        self._functions: dict[str, RuleFunction] = {}
        self.parsers: dict[str, IdParser] = {}  # by annotation column
        for function in functions:
            self.add(function)

    def add(self, function: RuleFunction) -> None:
        existing = self._functions.get(function.name)
        # The same definition again (e.g. a module reloaded) just replaces it.
        if existing is not None and existing.source != function.source:
            raise RuleFunctionError(
                f"{function.source}: rule function '{function.name}' is already"
                f" defined at {existing.source}"
            )
        self._functions[function.name] = function

    def add_parser(self, parser: IdParser) -> None:
        existing = self.parsers.get(parser.column)
        if existing is not None and existing.source != parser.source:
            raise RuleFunctionError(
                f"{parser.source}: column '{parser.column}' already has an ID"
                f" parser, defined at {existing.source}"
            )
        self.parsers[parser.column] = parser

    def update(self, other: FunctionRegistry) -> None:
        """Add everything in `other`."""
        for function in other:
            self.add(function)
        for parser in other.parsers.values():
            self.add_parser(parser)

    def get(self, name: str) -> RuleFunction:
        try:
            return self._functions[name]
        except KeyError:
            close = difflib.get_close_matches(name, self._functions, n=3)
            hint = f" Did you mean {' or '.join(close)}?" if close else ""
            raise RuleError(
                f"Unknown function '{name}'.{hint} User functions are loaded with"
                " --functions FILE."
            ) from None

    def __contains__(self, name: str) -> bool:
        return name in self._functions

    def __iter__(self):
        return iter(self._functions.values())

    def __len__(self) -> int:
        return len(self._functions)

    def with_files(self, paths: Iterable[str | Path]) -> FunctionRegistry:
        """A copy of this registry with everything each Python file defines added."""
        registry = FunctionRegistry()
        for added in (self, *map(load_functions_file, paths)):
            registry.update(added)
        return registry


# Built-in functions, and any defined in modules imported the normal way.
default_functions = FunctionRegistry()

# Where `@rule_function` registers. `load_functions_file` points it at a fresh
# registry while a user's file runs, so user functions never leak between runs.
_registering_into: ContextVar[FunctionRegistry] = ContextVar(
    "_registering_into", default=default_functions
)


def load_functions_file(path: str | Path) -> FunctionRegistry:
    """Run a Python file and return the ``@rule_function`` functions and
    ``@id_parser`` parsers it defines."""
    path = Path(path)
    if not path.is_file():
        raise RuleFunctionError(f"Functions file not found: {path}")
    module_name = f"dram_rules_user_functions_{abs(hash(path.resolve()))}"
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    registry = FunctionRegistry()
    token = _registering_into.set(registry)
    try:
        spec.loader.exec_module(module)
    except RuleError:
        raise
    except Exception as e:
        raise RuleFunctionError(f"Error loading functions file {path}: {e}") from e
    finally:
        _registering_into.reset(token)
    if not registry and not registry.parsers:
        raise RuleFunctionError(
            f"No @rule_function functions or @id_parser parsers found in {path}"
        )
    return registry


# ---------------------------------------------------------------------------
# Parsing annotation columns into identifiers
#
# A parser takes a column name and returns an expression giving the list of
# identifiers in each cell. Parsers only *find* the ids; case and "EC:" prefixes
# are normalized once, later, by `match_key`, so "3.2.1.4", "EC:3.2.1.4" and
# "ec:3.2.1.4" all match each other.
# ---------------------------------------------------------------------------


def _text(col: str) -> pl.Expr:
    return pl.col(col).cast(pl.String)


def split_on(sep: str):
    """Parser for cells holding ids separated by `sep`, with or without spaces
    around them: "K00001,K00002", or "fluoroquinolone antibiotic; tetracycline
    antibiotic" as RGI writes it."""
    return lambda col: (
        _text(col).str.split(sep).list.eval(pl.element().str.strip_chars())
    )


def find_all(pattern: str):
    """Parser whose ids are every match of the regex `pattern` in the cell.
    Note: Polars returns the *whole* match and ignores capture groups."""
    return lambda col: _text(col).str.extract_all(pattern)


def aro_numbers(col: str) -> pl.Expr:
    """CARD ARO numbers inside hit descriptions,
    "gb|AAF86697.1|ARO:3001817|ACC-3 [Hafnia alvei]" -> ["3001817"]."""
    return _text(col).str.extract_all(r"ARO:\d+").list.eval(pl.element().str.slice(4))


def whole_cell(col: str) -> pl.Expr:
    """Parser for cells that are a single id."""
    return pl.concat_list(_text(col))


def without_version(col: str) -> pl.Expr:
    """Parser for a single accession, dropping its version: PF00001.23 -> PF00001."""
    return pl.concat_list(_text(col).str.replace(r"\.\d+$", ""))


def first_word_of_each(sep: str):
    """Parser for "<id> <description>" entries separated by `sep`,
    e.g. "M1 some desc, M2 other" -> ["M1", "M2"]."""
    return lambda col: (
        _text(col)
        .str.split(sep)
        .list.eval(pl.element().str.strip_chars().str.split(" ").list.first())
    )


def dbcan_ecs(col: str) -> pl.Expr:
    """dbCAN sub EC numbers with hit counts, "3.2.1.4:4;3.2.1.-:1" -> ["3.2.1.4", "3.2.1.-"].
    A lone "-" means no EC."""
    return _text(col).replace("-", None).str.replace_all(r":\d+", "").str.split(";")


def cazy_families(col: str) -> pl.Expr:
    """dbCAN hits, each subfamily or model variant also giving its CAZy family,
    so family rules count it: "GH13_26;GT2_Glycos_transf_2" ->
    ["GH13_26", "GT2_Glycos_transf_2", "GH13", "GT2"]."""
    ids = split_on(";")(col)
    families = ids.list.eval(pl.element().str.extract(r"^([A-Za-z]+\d+)_", 1))
    return pl.concat_list(ids, families.list.drop_nulls()).list.unique(
        maintain_order=True
    )


def tcdb_ids(col: str) -> pl.Expr:
    """TCDB hits "<TC number>-<accession>", each also giving its TC number and the
    TC number's subfamily and family: "2.A.7.1.6-O31792" ->
    ["2.A.7.1.6-O31792", "2.A.7.1.6", "2.A.7.1", "2.A.7"]."""
    hit = _text(col).str.strip_chars()
    levels = hit.str.extract(r"^(\d+\.[A-Z]\.\d+(?:\.\d+)*)", 1).str.split(".")
    # Down to the family (class.subclass.family); "2.A" and "2" are too broad.
    tc_numbers = [levels.list.head(n).list.join(".") for n in (5, 4, 3)]
    return (
        pl.concat_list(hit, *tc_numbers)
        .list.drop_nulls()
        .list.unique(maintain_order=True)
    )


def cazy_ecs(col: str) -> pl.Expr:
    """EC numbers inside CAZy hit descriptions, written "(EC 3.2.1.4)" or "EC:3.2.1.4"."""
    return _text(col).str.replace_all(r"EC\s+", "EC:").str.extract_all(r"EC:[\d.\-]+")


# Known annotation columns and how to read them. Any other column is still
# searched: see `parse_ids` for the fallbacks.
ID_PARSERS = {
    "camper_id": whole_cell,
    "fegenie_id": whole_cell,
    "sulfur_id": whole_cell,
    "kegg_genes_id": whole_cell,
    "kofam_genes_id": whole_cell,
    "ko_id": split_on(","),
    "kegg_id": split_on("/"),
    "kofam_id": split_on("/"),
    "peptidase_family": split_on(";"),
    "merops_family": split_on(";"),
    "dbcan_id": cazy_families,
    "dbcan_sub_id": split_on(";"),
    "dbcan_sub_substrate": split_on(";"),
    "cazy_subfam_ec": find_all(EC_DIGITS),
    "pfam_hits": find_all(PFAM),
    "pfam_id": find_all(PFAM),
    "cazy_hits": cazy_ecs,
    "dbcan_sub_ec": dbcan_ecs,
    "tcdb_id": tcdb_ids,
    "methyl_id": first_word_of_each(","),
    # CARD's MMseqs2 hits name the ARO number only inside the description.
    "card_description": aro_numbers,
    # RGI joins several values with "; ".
    "rgi_amr_gene_family": split_on(";"),
    "rgi_drug_class": split_on(";"),
    "rgi_resistance_mechanism": split_on(";"),
}

# Fallbacks for columns not listed above, by name suffix, then for anything else.
SUFFIX_PARSERS = {"_acc": without_version, "_EC": find_all(EC_NUMBER)}
DEFAULT_PARSER = whole_cell


def parse_ids(col: str, parser: Callable[[str], pl.Expr] | None = None) -> pl.Expr:
    """Expression turning annotation column `col` into a list of the Gene IDs in
    each cell, read as Refine reads them, or by `parser` when given. An empty
    cell gives an empty list.

    A parser takes a column name and returns an expression giving a list of ids
    per cell, such as `split_on(";")`. It needn't handle empty cells.

    Ids keep the annotations' spelling: compare them to other ids by `match_key`.
    """
    parser = (
        parser
        or ID_PARSERS.get(col)
        or next(
            (p for suffix, p in SUFFIX_PARSERS.items() if col.endswith(suffix)),
            DEFAULT_PARSER,
        )
    )
    ids = parser(col).list.eval(pl.element().filter(pl.element() != ""))
    return ids.fill_null(pl.lit([], dtype=pl.List(pl.String)))


def match_key(ids: pl.Expr) -> pl.Expr:
    """Key for matching ids, equal for two ids that match: uppercase, without
    "EC:" at the start or after a ";", so 3.2.1.4 matches EC:3.2.1.4."""
    # ${1} keeps the separator, so GH107;EC:3.2.1.212 becomes GH107;3.2.1.212
    # rather than GH1073.2.1.212.
    return ids.str.to_uppercase().str.replace_all(r"(^|;)EC:", "${1}")


def id_columns(columns: Iterable[str]) -> list[str]:
    """The annotation columns Refine searches for Gene IDs: all but those known
    never to hold any, such as positions and Sample Columns. The genome column
    is left out only when it is named `genome`."""
    return [
        col
        for col in columns
        if col
        and col not in NON_ID_ANNOTATION_COLUMNS
        and not col.startswith(SAMPLE_COLUMN_PREFIX)
    ]


@rule_function
def percent(n: int, genes: GeneSet) -> PerSample:
    """At least `n` percent of the set's parts are present."""
    return genes.present.mean(axis=1) >= n / 100.0


@rule_function
def at_least(
    n: int, genes: GeneSet, mode: Literal["PRESENCE", "COUNTS"] = "PRESENCE"
) -> PerSample:
    """PRESENCE: at least `n` of the set's parts are present.
    COUNTS: the parts' hit counts add up to at least `n`."""
    hits = genes.counts if mode == "COUNTS" else genes.present
    return hits.sum(axis=1) >= n


@rule_function(needs_columns=("taxonomy",))
def tax(rows: Rows, label: str, regex: bool = False) -> PerSample:
    """Any of the sample's rows has a taxonomy containing `label` (plain text
    unless `regex=true`)."""
    matches = pl.col("taxonomy").cast(pl.String).str.contains(label, literal=not regex)
    return rows.per_sample(matches.any(), fill=False)


@rule_function
def filter_contains(col: Column, text: str, regex: bool = False) -> RowFilter:
    """Rows whose `col` contains `text` (plain text unless `regex=true`)."""
    return pl.col(col).cast(pl.String).str.contains(text, literal=not regex)


@rule_function
def filter_compare(col: Column, op: Op, value: float) -> RowFilter:
    """Rows whose numeric `col` compares to `value` with `op`, e.g. `>=`."""
    return op(pl.col(col).cast(pl.Float64), value)


@rule_function
def count_rows(rows: Rows, op: Op, n: float) -> PerSample:
    """The sample's number of rows compares to `n` with `op`."""
    return op(rows.per_sample(pl.len(), fill=0), n)


@rule_function
def sum_column(rows: Rows, col: Column, op: Op, value: float) -> PerSample:
    """The total of `col` over the sample's rows compares to `value` with `op`."""
    return op(rows.per_sample(pl.col(col).cast(pl.Float64).sum(), fill=0.0), value)


@rule_function(needs_columns=("scaffold", "gene_number"))
def cluster(
    rows: Rows,
    width: int | Literal["contig"],
    genes: GeneSetGenes,
    n: int = 0,
    mode: Literal["PRESENCE", "COUNTS"] = "PRESENCE",
) -> Genes:
    """Some `width` genes in a row on one contig, or a whole contig, hold at
    least `n` of the set's parts (0: all of them). COUNTS: at least `n` of those
    genes hold any part."""
    if mode == "COUNTS" and n == 0:
        raise RuleError("cluster(): mode=COUNTS needs n, the number of genes")
    n = n or len(genes.labels)
    if width != "contig" and width < 1:
        raise RuleError(f"cluster(): width must be at least 1 gene, got {width}")
    most = len(genes.labels) if mode == "PRESENCE" else width
    if n < 0 or (most != "contig" and n > most):
        raise RuleError(f"cluster(): n={n} can never hold; it must be 0 to {most}")
    contig = list(dict.fromkeys([rows.sample_col, "genome", "scaffold"]))
    gene = list(dict.fromkeys([rows.sample_col, "genome", "query_id"]))
    position = pl.col("gene_number").cast(pl.Int64)
    found = pl.col("part" if mode == "PRESENCE" else "gene_number").n_unique()
    placed = (
        rows.df.lazy()
        .select(*gene, "scaffold", position)
        .drop_nulls()
        .join(genes.genes.lazy(), on=gene)
        .sort("gene_number")
    )
    if width == "contig":
        return placed.filter(found.over(contig) >= n).collect()
    windows = (
        placed.sort(*contig, "gene_number")
        .rolling("gene_number", period=f"{width}i", group_by=contig)
        .agg(found=found)
        .filter(pl.col("found") >= n)
        .sort("gene_number")
    )
    return (
        placed.join_asof(
            windows,
            on="gene_number",
            by=contig,
            strategy="forward",
            tolerance=width - 1,
            check_sortedness=False,
        )
        .drop_nulls("found")
        .collect()
    )


__all__.extend(function.name for function in default_functions)


@dataclass(frozen=True)
class CompiledRules:
    rules: dict[str, Expr]  # compiled top-level rules, aliases expanded
    needed_features: set[str]  # gene IDs any rule looks up, uppercase
    needed_features_raw: set[str]  # the same, as written in the rules
    features_by_rules: dict[str, set[str]]
    df: pl.DataFrame
    # Parsed `rule_options` JSON per rule name; rules without options are absent.
    rule_options: dict[str, dict] = field(default_factory=dict)
    functions: FunctionRegistry = field(default_factory=lambda: default_functions)
    label_col: str = DEFAULT_LABEL_COLUMN  # the sheet's label column, as found
    group_col: str | None = None  # the sheet's Group column, as found

    _filters: dict[str, Expr | None] = field(default_factory=dict, repr=False)

    def row_filter(
        self, alias: str, *, columns: Iterable[str] | None = None
    ) -> pl.Expr:
        """Build a Polars expression for an Alias named without its leading @.

        Pass the available column names for the same pruning as a Rule Sheet.
        If the filter as a whole is unavailable, raise RuleError.
        """
        from dram_rules.rule_parser.rules import row_filter

        return row_filter(self, alias, columns)

    @property
    def reads_rows(self) -> bool:
        """Whether any rule calls a function that reads annotation rows."""
        from dram_rules.rule_parser.rules import BoundCall, GeneGroup, walk

        return any(
            (isinstance(node, BoundCall) and node.function.rows_param is not None)
            or (isinstance(node, GeneGroup) and node.reads_rows)
            for expr in self.rules.values()
            for node in walk(expr)
        )

    @classmethod
    def from_rules(
        cls,
        rules_path: str | Path | None = None,
        rules: pl.DataFrame | pl.LazyFrame | None = None,
        label_col: str | None = None,
        alias_col: str | None = None,
        group_col=None,
        group_col_backups=BACKUP_GROUPBY_COLUMNS,
        functions: FunctionRegistry | None = None,
        function_files: Sequence[str | Path] = (),
        common_rules_path: str | Path | None = COMMON_RULES,
        **kwargs,
    ) -> CompiledRules:
        """Load, expand and compile a rule sheet (other arguments as for `load_rules`).

        Supply a TSV path or a Polars frame via `rules`. The default Common
        Alias Sheet matches the CLI. Pass `common_rules_path=None` to omit it.

        The label, alias and Group columns are the first of their default and
        backups the sheet has (`definitions.py`), unless given; a given column
        the sheet lacks, or no Group column at all, is a RuleError.
        `functions` are the functions rules may call (default: the built-ins);
        `function_files` are Python files of extra `@rule_function`s and
        `@id_parser`s to add.
        """
        from dram_rules.rule_parser.rules import _scan_rules_tsv, compile_rules

        if functions is None:
            functions = default_functions
        functions = functions.with_files(function_files)
        if rules_path is not None and rules is None:
            sheet = _scan_rules_tsv(rules_path)
        elif rules is not None and rules_path is None:
            sheet = rules.lazy()
        else:
            raise RuleError("Give exactly one of rules_path or rules")
        return compile_rules(
            cls,
            sheet,
            functions,
            label_col,
            alias_col,
            group_col,
            group_col_backups,
            common_rules_path,
            **kwargs,
        )


EvaluationLevel = Literal["gene", "genome", "sample"]


@dataclass(frozen=True, eq=False)
class RuleResults(Mapping[str, pl.DataFrame]):
    """A sheet's rules evaluated at one Evaluation Level: one frame per Group,
    keyed by the Group's value, in sheet order. It names the frames' columns,
    so readers don't need to look for them."""

    groups: dict[str, pl.DataFrame]
    label: str  # the column of the rules' labels
    # The columns describing each rule, the same for every genome or sample:
    # the label, the Group and any additional columns asked for.
    rule_cols: tuple[str, ...]
    # Per Group: its Presence ("present") or Coverage ("coverage_percentage")
    # column; "gene_count" at the gene level.
    value_cols: dict[str, str]
    # sample_abundance, mean_sample_abundance, or the gene level's abundance
    # struct; None without abundances.
    abundance: str | None = None
    # Genome and sample levels: the genes that made each rule hold, for its calls
    # of functions returning `Genes`; None when no rule has one.
    genes: pl.DataFrame | None = None

    def __getitem__(self, group: str) -> pl.DataFrame:
        return self.groups[group]

    def __iter__(self) -> Iterator[str]:
        return iter(self.groups)

    def __len__(self) -> int:
        return len(self.groups)


@dataclass(frozen=True)
class Hits:
    """Build with `Hits.load`; evaluate sheets with `evaluate`."""

    hits: pl.DataFrame  # query_id, genome, hit: one row per Hit
    rows: pl.LazyFrame  # annotation and tRNA rows, for rules that read rows
    genes: pl.LazyFrame  # annotation rows only, for Meta and taxonomy
    genomes: list[str]  # annotation and tRNA genomes, sorted
    samples: list[str] | None = None  # the mapping file's samples, if given
    genome_hits: pl.DataFrame | None = None  # hits + mean_sample_abundance
    sample_hits: pl.DataFrame | None = None  # hits + sample, sample_abundance
    sample_rows: pl.LazyFrame | None = None  # rows, once per sample holding them
    # query_id or genome, then one column per sample (missing as 0), for the gene level
    abundances: pl.DataFrame | None = None

    @classmethod
    def load(
        cls,
        annotations: str | Path | pl.DataFrame | pl.LazyFrame,
        sheets: Iterable[CompiledRules],
        *,
        fasta_column: str | None = None,
        split_columns: dict[str, str] | None = None,
        trna: Path | None = None,
        mapping: Path | None = None,
    ) -> Hits:
        """The Hits of every Gene ID the `sheets` need. The genome column is
        `fasta_column`, or when it isn't given the first of the default and its
        backups; `trna` is a tRNAscan file
        and `mapping` a mapping file of abundances per gene or per genome.
        `split_columns` maps an annotation column to the separator between the
        ids in its cells, for a column whose cells hold several. The sheets'
        functions files can give a column a parser (`@id_parser`) instead.
        Raises FastaColumnError for annotations without the `fasta_column`
        named, and ValueError for annotations without a genome column, or a
        mapping file that matches neither genes nor genomes."""
        from dram_rules.hits import load_hits

        return load_hits(
            cls, annotations, sheets, fasta_column, split_columns, trna, mapping
        )

    def evaluate(
        self,
        compiled: CompiledRules,
        level: EvaluationLevel,
        additional_cols: list[str] | None = None,
    ) -> RuleResults:
        """`rules.evaluate` at `level`, with abundance when a mapping file was
        given: Gene Abundance sums at the gene level, Sample Abundance at the
        genome and sample levels. The sample level needs a mapping file."""
        from dram_rules.rule_parser.rules import evaluate

        if level == "sample":
            if self.samples is None:
                raise ValueError("The sample level needs a mapping file")
            return evaluate(
                compiled,
                self.sample_hits,
                self.sample_rows,
                "sample",
                self.samples,
                additional_cols=additional_cols,
                abundance_col="sample_abundance",
            )
        if level == "genome" and self.samples is not None:
            return evaluate(
                compiled,
                self.genome_hits,
                self.rows,
                "genome",
                self.genomes,
                additional_cols=additional_cols,
                abundance_col="mean_sample_abundance",
            )
        return evaluate(
            compiled,
            self.hits,
            self.rows,
            level,
            self.genomes,
            additional_cols=additional_cols,
            gene_abundances=self.abundances if level == "gene" else None,
        )
