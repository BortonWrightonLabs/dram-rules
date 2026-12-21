from __future__ import annotations

import contextlib
import functools
import json
import logging
import operator
import re
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, ClassVar, Literal

import numpy as np
import polars as pl
from lark import Lark, LarkError, Transformer

from dram_rules.definitions import (
    BACKUP_ALIAS_COLUMNS,
    BACKUP_GROUPBY_COLUMNS,
    BACKUP_LABEL_COLUMNS,
    COMMON_RULES,
    DEFAULT_ALIAS_COLUMN,
    DEFAULT_GROUPBY_COLUMN,
    DEFAULT_LABEL_COLUMN,
    TIER_COLUMN,
)
from dram_rules.processing.process_annotations import scan_tsv
from dram_rules.rules_api import (
    NON_ID_ANNOTATION_COLUMNS,
    ArgKind,
    FunctionRegistry,
    GeneSet,
    GeneSetGenes,
    Op,
    Param,
    Rows,
    RuleError,
    RuleFunction,
    ValueKind,
    default_functions,
    id_columns,
    match_key,
    parse_ids,
)

logger = logging.getLogger(__name__)

COVERAGE_MODES = ("steps", "subunits")

# Extra identifiers built by joining ids from several columns with ";".
# Every id from the first column is paired with every id from the next,
# e.g. dbcan_id "GH5;GH9" + dbcan_sub_ec "3.2.1.4" -> "GH5;3.2.1.4", "GH9;3.2.1.4".
COMPUTED_COLUMNS: dict[str, tuple[str, ...]] = {
    "dbcan_id_ec": ("dbcan_id", "dbcan_sub_ec"),
}

# Between the columns a Gene ID is scoped to, as in `fegenie_id+iron_id@MtrA`
# (rules.lark `columns`).
SCOPE_SEPARATOR = "+"

_TRUE_WORDS = {"true", "yes", "t", "1"}
_FALSE_WORDS = {"false", "no", "f", "0"}
_OLD_OPERATORS = {"ge": ">=", "gt": ">", "le": "<=", "lt": "<", "eq": "==", "ne": "!="}

# Functions removed from the rule language, and what to write instead.
_REMOVED_FUNCTIONS = {
    "path_steps": "write the steps as the rule itself (A, B, C) and give it"
    ' rule_options {"coverage":"steps"}',
    "path_subunits": "write the subunits as the rule itself (A & B & C) and give it"
    ' rule_options {"coverage":"subunits"}',
    "column_count_values": "use filter_compare(col, >=, value) -> count_rows(>=, count),"
    " e.g. column_count_values(col,ge,4,ge,3) becomes"
    " filter_compare(col, >=, 4) -> count_rows(>=, 3)",
    "column_sum_values": "use sum_column(col, op, value), e.g. sum_column(col, >=, 10)",
}

EvaluationLevel = Literal["gene", "genome", "sample"]
EVALUATION_LEVELS = ("gene", "genome", "sample")


# ---------------------------------------------------------------------------
# Rule syntax tree
#
# Every node prints as rule text (`str(node)`), for messages, and lists its
# child nodes (`children()`), so tree walks are written once (`walk`).
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Expr:
    """A node of a parsed rule."""

    def children(self) -> tuple[Expr, ...]:
        return ()

    def with_children(self, children: tuple[Expr, ...]) -> Expr:
        """A copy with new child nodes (same order as `children()`)."""
        return self

    def pprint(self):
        """Pretty print the expression for debugging."""
        from pprint import pprint

        pprint(self)


def walk(expr: Expr):
    """`expr` and every node below it."""
    yield expr
    for child in expr.children():
        yield from walk(child)


def _parenthesized(part: Expr) -> str:
    return f"({part})" if isinstance(part, (Combination, PipeChain)) else str(part)


@dataclass(frozen=True)
class Name(Expr):
    """A gene ID; `qualifier@value` counts only hits in annotation column
    `qualifier`, or in any of its `+`-separated columns (`a+b@value`). As a
    function argument it can also be a bare word, such as a
    column name, a number or a choice like COUNTS, depending on the parameter."""

    value: str
    qualifier: str | None = None

    @property
    def columns(self) -> list[str]:
        """The annotation columns a scoped gene ID is looked up in."""
        return self.qualifier.split(SCOPE_SEPARATOR) if self.qualifier else []

    def __str__(self):
        return f"{self.qualifier}@{self.value}" if self.qualifier else self.value


@dataclass(frozen=True)
class Alias(Expr):
    """`@name`, before expansion."""

    value: str

    def __str__(self):
        return f"@{self.value}"


@dataclass(frozen=True)
class Scoped(Expr):
    """`columns@(part)`: every Gene ID in `part` without columns of its own
    counts only hits in `columns`. Removed when compiling."""

    columns: tuple[str, ...]
    part: Expr

    def children(self):
        return (self.part,)

    def with_children(self, children):
        return Scoped(self.columns, children[0])

    def __str__(self):
        return f"{SCOPE_SEPARATOR.join(self.columns)}@({self.part})"


@dataclass(frozen=True)
class GeneGroup(Expr):
    """`{part}`: per sample, the number of genes (annotation rows) that each
    satisfy `part` on their own. Inside, Gene IDs and row filters both test
    the gene."""

    part: Expr

    def children(self):
        return (self.part,)

    def with_children(self, children):
        return GeneGroup(children[0])

    @property
    def reads_rows(self) -> bool:
        """Whether testing the group reads annotation rows, not only Hits:
        for its row filters, or to find genes without any of its Gene IDs."""
        return not _needs_gene_id(self.part) or any(
            isinstance(node, BoundCall) for node in walk(self.part)
        )

    def __str__(self):
        return f"{{{self.part}}}"


def _gives_genes(expr: Expr) -> bool:
    """Whether `expr` says which genes made it hold: a gene group, or a call of
    (or a pipe into) a function returning `Genes`."""
    match expr:
        case GeneGroup():
            return True
        case BoundCall(function=function):
            return function.returns_genes
        case PipeChain(parts=parts):
            return _gives_genes(parts[-1])
    return False


def _parts_giving_genes(expr: Expr) -> Iterator[Expr]:
    """The parts of `expr` that `_gives_genes`, without those inside another."""
    if _gives_genes(expr):
        yield expr
        return
    for child in expr.children():
        yield from _parts_giving_genes(child)


def _returns_genes(expr: Expr) -> bool:
    """Whether `expr` calls a function returning `Genes`, itself or by a pipe."""
    return _gives_genes(expr) and not isinstance(expr, GeneGroup)


def _needs_gene_id(expr: Expr) -> bool:
    """Whether a gene with none of the Gene IDs in `expr` can't satisfy it, so
    only genes with one of them need testing. False when unsure (`not(...)`)."""
    match expr:
        case Name():
            return True
        case And(parts=parts):
            return any(_needs_gene_id(p) for p in parts)
        case Or(parts=parts):
            return all(_needs_gene_id(p) for p in parts)
    return False


@dataclass(frozen=True)
class AliasRef(Expr):
    """An expanded `@name`: its definition, plus where it came from, so
    messages can name the alias the user wrote. Removed when compiling."""

    name: str
    body: Expr

    def children(self):
        return (self.body,)

    def with_children(self, children):
        return AliasRef(self.name, children[0])

    def __str__(self):
        return f"@{self.name}"


@dataclass(frozen=True)
class Number(Expr):
    value: float

    def __str__(self):
        return f"{self.value:g}"


@dataclass(frozen=True)
class String(Expr):
    value: str

    def __str__(self):
        return json.dumps(self.value)


@dataclass(frozen=True)
class OpLit(Expr):
    """A comparison operator written as a function argument, e.g. `>=`."""

    symbol: str

    def __str__(self):
        return self.symbol


@dataclass(frozen=True)
class Not(Expr):
    """`not(x)`: negates a per-sample value, or a row filter. Part of the
    language (like `&` and `|`), so it takes the kind of its argument."""

    part: Expr

    def children(self):
        return (self.part,)

    def with_children(self, children):
        return Not(children[0])

    def __str__(self):
        return f"not({self.part})"


@dataclass(frozen=True)
class Combination(Expr):
    """Parts joined by one operator: `a & b`, `a | b`, or steps `a, b`."""

    parts: tuple[Expr, ...]

    separator: ClassVar[str]
    needs_all: ClassVar[bool]  # True: all parts must be present; False: any part

    def children(self):
        return self.parts

    def with_children(self, children):
        return type(self)(tuple(children))

    def __str__(self):
        return self.separator.join(_parenthesized(p) for p in self.parts)


class And(Combination):
    separator = " & "
    needs_all = True


class Or(Combination):
    separator = " | "
    needs_all = False


class Steps(Combination):
    """`a, b, c`: present when every step is present."""

    separator = ", "
    needs_all = True


@dataclass(frozen=True)
class Call(Expr):
    """A function call as written, before it is matched to its definition."""

    value: str
    args: tuple[Expr, ...] = ()
    kwargs: tuple[tuple[str, Expr], ...] = ()

    def children(self):
        return (*self.args, *(v for _, v in self.kwargs))

    def with_children(self, children):
        n = len(self.args)
        kwargs = tuple((k, v) for (k, _), v in zip(self.kwargs, children[n:]))
        return Call(self.value, tuple(children[:n]), kwargs)

    def __str__(self):
        items = [str(a) for a in self.args] + [f"{k}={v}" for k, v in self.kwargs]
        return f"{self.value}({', '.join(items)})"


@dataclass(frozen=True)
class PipeChain(Expr):
    """`source -> call -> ... -> call`: row filters, then a per-sample summary."""

    parts: tuple[Expr, ...]

    def children(self):
        return self.parts

    def with_children(self, children):
        return PipeChain(tuple(children))

    def __str__(self):
        return " -> ".join(_parenthesized(p) for p in self.parts)


@dataclass(frozen=True)
class BoundCall(Expr):
    """A call matched to its function, with its arguments converted: one value
    per parameter of `function` (a tuple for `*args` parameters). Literal
    arguments are Python values; sub-rule arguments are compiled `Expr`s."""

    function: RuleFunction
    args: tuple[Any, ...]
    kind: (
        ValueKind  # what the call returns: ValueKind.PER_SAMPLE or ValueKind.ROW_FILTER
    )

    def children(self):
        found = []
        for param, value in zip(self.function.params, self.args):
            if param.kind.is_expression:
                found += value if param.variadic else (value,)
        return tuple(found)

    def with_children(self, children):
        new, args = iter(children), []
        for param, value in zip(self.function.params, self.args):
            if param.kind.is_expression and param.variadic:
                value = tuple(next(new) for _ in value)
            elif param.kind.is_expression:
                value = next(new)
            args.append(value)
        return replace(self, args=tuple(args))

    def __str__(self):
        def text(value):
            if isinstance(value, bool):
                return "true" if value else "false"
            return str(value)

        items = []
        for param, value in zip(self.function.params, self.args):
            if param.variadic:
                items += [text(v) for v in value]
            elif param.required and not param.keyword_only:
                items.append(text(value))
            else:
                items.append(f"{param.name}={text(value)}")
        return f"{self.function.name}({', '.join(items)})"


@dataclass(frozen=True)
class _KeywordArg:
    name: str
    value: Expr


class ASTTransformer(Transformer):
    def simple_name(self, items):
        return Name(value=str(items[0]), qualifier=None)

    def columns(self, items):
        return tuple(str(item) for item in items)

    def qualified_name(self, items):
        columns, value = items
        return Name(value=str(value), qualifier=SCOPE_SEPARATOR.join(columns))

    def scoped(self, items):
        columns, part = items
        return Scoped(columns, part)

    def gene_group(self, items):
        return GeneGroup(items[0])

    def scoped_gene_group(self, items):
        columns, part = items
        return Scoped(columns, GeneGroup(part))

    def quoted_name(self, items):
        val_index = 0 if (len(items) == 1) else 1
        items[val_index] = (
            items[val_index][1:-1].replace(r"\`", "`").replace(r"\\", "\\")
        )  # remove backticks
        if len(items) == 2:
            return self.qualified_name(items)
        return self.simple_name(items)

    def alias_name(self, items):
        return Alias(value=str(items[0]))

    def quoted_alias_name(self, items):
        value = str(items[0])
        value = value[1:-1].replace(r"\`", "`").replace(r"\\", "\\")
        return Alias(value=value)

    def number(self, items):
        return Number(float(str(items[0])))

    def string(self, items):
        return String(json.loads(str(items[0])))

    def op(self, items):
        return OpLit(str(items[0]))

    def and_(self, items):
        return And(parts=tuple(items))

    def or_(self, items):
        return Or(parts=tuple(items))

    def group(self, items):
        # parentheses are just grouping, not a node
        assert len(items) == 1, "Grouping isn't supposed to change number of items"
        return items[0]

    def step_(self, items):
        return Steps(tuple(items))

    def kwarg(self, items):
        name, value = items
        return _KeywordArg(str(name), value)

    def call(self, items):
        name = str(items[0])
        args, kwargs = [], []
        for item in items[1:]:
            if item is None:  # empty argument list
                continue
            if isinstance(item, _KeywordArg):
                kwargs.append((item.name, item.value))
            elif kwargs:
                raise RuleError(
                    f"{name}(): positional argument {item} after keyword arguments"
                )
            else:
                args.append(item)
        if name == "not":
            if len(args) != 1 or kwargs:
                raise RuleError("not() takes exactly one argument")
            return Not(args[0])
        return Call(name, tuple(args), tuple(kwargs))

    def pipe_(self, items):
        return PipeChain(tuple(items))


@functools.cache
def _get_parser() -> Lark:
    """Build the LALR parser once; building the tables isn't free."""
    grammar = (Path(__file__).parent / "rules.lark").read_text()
    return Lark(grammar, parser="lalr", transformer=ASTTransformer())


def _parse_rule_expr(parser: Lark, expr_str: str) -> Expr:
    """Parse one rule string, turning Lark errors into friendlier RuleErrors."""
    try:
        return parser.parse(expr_str)
    except RuleError as e:  # raised by ASTTransformer while parsing
        raise RuleError(f"{e} in rule: {expr_str}") from None
    except LarkError as e:
        # Brackets and parentheses inside quotes or backticks are text, not syntax.
        syntax = re.sub(r'"(?:[^"\\]|\\.)*"|`(?:[^`\\]|\\.)*`', "", expr_str)
        if "[" in syntax or "]" in syntax:
            raise RuleError(
                f"Square brackets `[...]` are not rule syntax. Use parentheses `(...)` instead, as in `at_least(2, (A, B, C))` or `(A | B) & C`: {expr_str}"
            ) from e
        if syntax.count("(") != syntax.count(")"):
            raise RuleError(
                f"Possible mismatched parentheses in rule expression: {expr_str}"
            ) from e
        if expr_str.count("&") > 0 and expr_str.count("|") > 0:
            # both used; likely missing parentheses
            raise RuleError(
                f"Possible ambiguous use of '&' or '|' without surrounding parentheses `( )`. Check that you don't have a situation like `A | B & C` or `A & B | C`. These are generally not allowed because they can be ambiguous. These should be written as `(A | B) & C` or `A | (B & C)`: {expr_str}."
            ) from e
        if hasattr(e, "get_context"):
            logger.error(e.get_context(expr_str))
            raise RuleError(
                f"Error parsing rule expression for unknown reason. Possible hints could be found from the lark parsing context: {e.get_context(expr_str)}"
            ) from e
        else:
            raise RuleError(
                f"Error parsing rule expression for unknown reason. Possible hints could be found in the above exceptions from the parsing library Lark: {expr_str}"
            ) from e


# ---------------------------------------------------------------------------
# Compiling: match calls to functions, convert arguments, check kinds
# ---------------------------------------------------------------------------


def builtin_functions() -> FunctionRegistry:
    """The built-in rule functions, registered by importing their module."""
    import dram_rules.rule_parser.functions  # noqa: F401

    return default_functions


def _word(expr: Expr) -> str | None:
    """A bare word or quoted string argument, as text."""
    if isinstance(expr, Name) and expr.qualifier is None:
        return expr.value
    if isinstance(expr, String):
        return expr.value
    return None


def _number(expr: Expr) -> float | None:
    if isinstance(expr, Number):
        return expr.value
    if isinstance(expr, Name) and expr.qualifier is None:
        try:
            return float(expr.value)
        except ValueError:
            return None
    return None


class _ArgumentError(RuleError):
    """A problem with a call's own arguments (not with a sub-rule inside them)."""


def _check_searched(expr: Expr, columns: Sequence[str]) -> None:
    if never := [c for c in columns if c in NON_ID_ANNOTATION_COLUMNS]:
        raise RuleError(
            f"{expr} can never match: {', '.join(never)} never holds Gene IDs"
        )


class RuleCompiler:
    """Turns parsed rules (aliases already expanded) into compiled rules.

    Each call is matched to its function and its arguments converted by
    parameter type. Every piece gets a kind, per-sample value or row filter,
    and the kinds are checked: row filters only before `->`, per-sample values
    everywhere else.
    """

    def __init__(self, functions: FunctionRegistry):
        self.functions = functions

    def compile_rule(self, expr: Expr) -> Expr:
        """Compile a whole rule, which must give a per-sample value."""
        return self.expect(expr, ValueKind.PER_SAMPLE)

    def compile(self, expr: Expr) -> tuple[Expr, ValueKind]:
        match expr:
            case Name():
                _check_searched(expr, expr.columns)
                return expr, ValueKind.PER_SAMPLE
            case Scoped(columns=columns, part=part):
                _check_searched(expr, columns)
                compiled, kind = self.compile(part)
                return scope_gene_ids(compiled, list(columns)), kind
            case GeneGroup(part=part):
                return GeneGroup(self.compile_gene(part)), ValueKind.PER_SAMPLE
            case Alias(value=name):
                raise RuleError(f"Undefined alias: @{name}")
            case Number() | String() | OpLit():
                raise RuleError(
                    f"{expr} is a literal value; it can only be a function argument"
                )
            case AliasRef(name=name, body=body):
                # Say which alias an error is in: the text in the message is
                # from that alias's definition, not from the rule itself.
                try:
                    return self.compile(body)
                except RuleError as e:
                    raise RuleError(f"in @{name}: {e}") from None
            case Not(part=part):  # same kind as its argument
                compiled, kind = self.compile(part)
                return Not(compiled), kind
            case Steps(parts=parts):  # steps are always per-sample
                parts = tuple(self.expect(p, ValueKind.PER_SAMPLE) for p in parts)
                return Steps(parts), ValueKind.PER_SAMPLE
            case Combination(parts=parts):  # & and |: all parts of one kind
                compiled = [self.compile(p) for p in parts]
                kinds = {kind for _, kind in compiled}
                if len(kinds) > 1:
                    raise RuleError(
                        f"'{expr}' mixes row filters and per-sample values"
                        f" with '{expr.separator.strip()}'"
                    )
                return expr.with_children(tuple(e for e, _ in compiled)), kinds.pop()
            case Call():
                return self.bind(expr)
            case PipeChain():
                return self.compile_pipe(expr), ValueKind.PER_SAMPLE
        raise TypeError(f"Unexpected rule node: {expr!r}")

    def compile_gene(self, expr: Expr) -> Expr:
        """Compile the inside of `{...}`: Gene IDs and row filters, joined by
        `&`, `|` and `not(...)`, all testing one gene."""
        match expr:
            case Name():
                _check_searched(expr, expr.columns)
                return expr
            case Scoped(columns=columns, part=part):
                _check_searched(expr, columns)
                return scope_gene_ids(self.compile_gene(part), list(columns))
            case AliasRef(name=name, body=body):
                try:
                    return self.compile_gene(body)
                except RuleError as e:
                    raise RuleError(f"in @{name}: {e}") from None
            case GeneGroup(part=part):  # a group of one gene inside another
                return self.compile_gene(part)
            case Not(part=part):
                return Not(self.compile_gene(part))
            case Steps():
                raise RuleError(
                    f"{expr}: steps (',') can't be inside {{...}}, which tests one gene"
                )
            case And() | Or():
                return expr.with_children(
                    tuple(self.compile_gene(p) for p in expr.parts)
                )
            case Call():
                bound, kind = self.bind(expr)
                if kind is ValueKind.ROW_FILTER:
                    return bound
            case BoundCall(kind=ValueKind.ROW_FILTER):
                return expr
        raise RuleError(
            f"{expr} can't be inside {{...}}, which tests one gene: only Gene IDs"
            " and row filters (filter_...) can"
        )

    def expect(self, expr: Expr, kind: ValueKind) -> Expr:
        compiled, got = self.compile(expr)
        if got is not kind:
            if got is ValueKind.ROW_FILTER:
                raise RuleError(
                    f"{expr} is a row filter; row filters can only be used before '->'"
                )
            raise RuleError(
                f"{expr} is per-sample and can't be used before '->';"
                " only row filters (filter_...) can"
            )
        return compiled

    def compile_pipe(self, pipe: PipeChain) -> PipeChain:
        *filters, last = pipe.parts
        compiled = [self.expect(f, ValueKind.ROW_FILTER) for f in filters]
        summary, kind = self.bind(last)
        if kind is not ValueKind.PER_SAMPLE:
            raise RuleError(
                f"{last} is a row filter, so it can't end a pipe; the last call"
                " must summarize rows per sample, e.g. count_rows(>=, 1)"
            )
        if summary.function.rows_param is None:
            raise RuleError(
                f"{summary.function.name}() doesn't read annotation rows, so it can't be used after '->'"
            )
        return PipeChain((*compiled, summary))

    def bind(self, call: Call) -> tuple[BoundCall, ValueKind]:
        if call.value in _REMOVED_FUNCTIONS and call.value not in self.functions:
            raise RuleError(
                f"{call.value}() is no longer part of the rule language;"
                f" {_REMOVED_FUNCTIONS[call.value]}"
            )
        function = self.functions.get(call.value)
        try:
            values = self._bind_arguments(function, call)
        except _ArgumentError as e:
            raise RuleError(f"{e} (expected {function.signature()})") from None
        return BoundCall(function, tuple(values), function.returns), function.returns

    def _bind_arguments(self, function: RuleFunction, call: Call):
        self._check_choices_given_by_keyword(function, call)
        positional = list(call.args)
        keywords: dict[str, Expr] = {}
        for name, value in call.kwargs:
            if name in keywords:
                raise _ArgumentError(f"{function.name}() got '{name}' twice")
            keywords[name] = value

        values = []
        for param in function.params:
            if param.variadic:
                raws, positional = positional, []
                values.append(
                    tuple(self._convert(function, param, raw) for raw in raws)
                )
                continue
            if positional and not param.keyword_only:
                raw = positional.pop(0)
                if param.name in keywords:
                    raise _ArgumentError(
                        f"{function.name}() got two values for '{param.name}'"
                    )
            elif param.name in keywords:
                raw = keywords.pop(param.name)
            elif param.required:
                raise _ArgumentError(
                    f"{function.name}() is missing argument '{param.name}'"
                )
            else:
                values.append(param.default)
                continue
            values.append(self._convert(function, param, raw))

        if positional:
            raise _ArgumentError(
                f"{function.name}() got too many arguments: {', '.join(str(a) for a in positional)}"
            )
        if keywords:
            valid = ", ".join(p.name for p in function.params) or "none"
            raise _ArgumentError(
                f"{function.name}() got unknown keyword(s) {', '.join(keywords)}; valid: {valid}"
            )
        return values

    def _check_choices_given_by_keyword(
        self, function: RuleFunction, call: Call
    ) -> None:
        """Catch a choice word passed positionally to an optional choice
        parameter that comes later, e.g. the earlier form
        at_least(2, PRESENCE, (...)). Otherwise the word would be read as the
        argument in that position (here a gene named PRESENCE)."""
        for position, raw in enumerate(call.args):
            word = _word(raw)
            if word is None:
                continue
            for param in function.params[position + 1 :]:
                if (
                    param.kind is ArgKind.CHOICE
                    and not param.required
                    and any(word.upper() == choice.upper() for choice in param.choices)
                ):
                    raise _ArgumentError(
                        f"{function.name}(): {word} is a value for '{param.name}', which is"
                        f" optional and comes later; write it as {param.name}={word}"
                        " after the other arguments"
                    )

    def _convert(self, function: RuleFunction, param: Param, raw: Expr) -> Any:
        """Convert one argument for `param`: a Python value, or a compiled sub-rule."""

        def wrong(expected: str, suggestion: str = ""):
            return _ArgumentError(
                f"{function.name}() argument '{param.name}' expects {expected}, got {raw}"
                + (f"; {suggestion}" if suggestion else "")
            )

        match param.kind:
            case ArgKind.INT:
                word = (_word(raw) or "").upper()
                for choice in param.choices:
                    if choice.upper() == word:
                        return choice
                number = _number(raw)
                if number is None or not float(number).is_integer():
                    raise wrong(" or ".join(["an integer", *param.choices]))
                return int(number)
            case ArgKind.FLOAT:
                number = _number(raw)
                if number is None:
                    raise wrong("a number")
                return float(number)
            case ArgKind.BOOL:
                word = (_word(raw) or "").lower()
                if word in _TRUE_WORDS:
                    return True
                if word in _FALSE_WORDS:
                    return False
                raise wrong("true or false")
            case ArgKind.STR | ArgKind.COLUMN:
                word = _word(raw)
                if word is None:
                    raise wrong(param.kind.value)
                return word
            case ArgKind.CHOICE:
                word = (_word(raw) or "").upper()
                for choice in param.choices:
                    if choice.upper() == word:
                        return choice
                raise wrong("one of " + ", ".join(param.choices))
            case ArgKind.OP:
                if isinstance(raw, OpLit):
                    return Op(raw.symbol)
                old = _OLD_OPERATORS.get((_word(raw) or "").lower())
                raise wrong(
                    "a comparison operator (>=, >, <=, <, ==, !=)",
                    f"use {old}" if old else "",
                )
            case ArgKind.PER_SAMPLE | ArgKind.GENE_SET:
                return self.expect(raw, ValueKind.PER_SAMPLE)
            case ArgKind.GENE_SET_GENES:
                parts = gene_set_parts(self.expect(raw, ValueKind.PER_SAMPLE))
                return Steps(tuple(GeneGroup(self.compile_gene(p)) for p in parts))
            case ArgKind.ROW_FILTER:
                return self.expect(raw, ValueKind.ROW_FILTER)
        raise TypeError(param.kind)


def gene_set_parts(expr: Expr) -> tuple[Expr, ...]:
    """The parts of a gene set: `(a, b)`, `(a | b)`, or a single part."""
    return expr.parts if isinstance(expr, (Steps, Or)) else (expr,)


def gene_ids(expr: Expr) -> set[str]:
    """The gene IDs a compiled rule looks up, `column@id` when scoped to a
    column. Compiling turns literal arguments (column names, numbers, ...) into
    values, so every `Name` left is a gene ID."""
    return {str(node) for node in walk(expr) if isinstance(node, Name)}


def scope_gene_ids(expr: Expr, columns: list[str]) -> Expr:
    """A compiled rule with each of its unscoped gene IDs scoped to `columns`."""
    if isinstance(expr, Name):
        return (
            expr if expr.qualifier else Name(expr.value, SCOPE_SEPARATOR.join(columns))
        )
    return expr.with_children(
        tuple(scope_gene_ids(child, columns) for child in expr.children())
    )


def _scan_rules_tsv(path: str | Path) -> pl.LazyFrame:
    """Lazily read a rules TSV, dropping rows that are entirely empty."""
    return scan_tsv(
        path, infer_schema_length=None, truncate_ragged_lines=True, drop_empty_rows=True
    )


@dataclass(frozen=True)
class CompiledRules:
    rules: dict[str, Expr]  # compiled top-level rules, aliases expanded
    needed_features: set[str]  # gene IDs any rule looks up, uppercase
    needed_features_raw: set[str]  # the same, as written in the rules
    features_by_rules: dict[str, set[str]]
    df: pl.DataFrame
    # Parsed `rule_options` JSON per rule name; rules without options are absent.
    rule_options: dict[str, dict] = field(default_factory=dict)
    functions: FunctionRegistry = field(default_factory=builtin_functions)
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
        if alias not in self._filters:
            raise RuleError(f"Undefined alias: @{alias}")
        expr = self._filters[alias]
        if expr is None:
            raise RuleError(f"Alias '@{alias}' is not a row filter")
        if columns is not None:
            expr, missing = prune(expr, set(columns))
            if expr is None:
                raise RuleError(
                    f"Alias '@{alias}' requires missing columns: {', '.join(sorted(missing))}"
                )
        required = set()
        for node in walk(expr):
            if isinstance(node, BoundCall):
                fn = node.function
                if fn.needs_evaluation_context:
                    raise RuleError(
                        f"Alias '@{alias}' needs sheet evaluation for {fn.name}()"
                    )
                required.update(_call_columns(node))
        mask = Evaluator([], {}, "genome", None).row_filter(expr)
        if columns is None:
            unchecked = required.difference(mask.meta.root_names())
            if unchecked:
                raise RuleError(
                    f"Alias '@{alias}': pass columns to check {', '.join(sorted(unchecked))}"
                )
        return mask

    @property
    def reads_rows(self) -> bool:
        """Whether any rule calls a function that reads annotation rows."""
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
        if functions is None:
            functions = builtin_functions()
        functions = functions.with_files(function_files)
        if rules_path is not None and rules is None:
            sheet = _scan_rules_tsv(rules_path)
        elif rules is not None and rules_path is None:
            sheet = rules.lazy()
        else:
            raise RuleError("Give exactly one of rules_path or rules")
        columns = sheet.collect_schema().names()
        given = [label_col, alias_col, group_col]
        if missing := [c for c in given if c and c not in columns]:
            raise RuleError(f"No column {missing}, given as a custom column")
        label_col = label_col or find_label_column(columns)
        alias_col = alias_col or next(
            (c for c in [DEFAULT_ALIAS_COLUMN, *BACKUP_ALIAS_COLUMNS] if c in columns),
            DEFAULT_ALIAS_COLUMN,
        )
        if kwargs.get("common_rules") is not None:
            common_rules_path = None
        definitions, rules, df = load_rules(
            rules=sheet,
            label_col=label_col,
            alias_col=alias_col,
            common_rules_path=common_rules_path,
            **kwargs,
        )
        compiler = RuleCompiler(functions)
        filters = {}

        # Check each alias on its own, so errors in unused aliases are found too.
        for name, expr in definitions.items():
            try:
                compiled, kind = compiler.compile(expand_macros(expr, definitions))
                filters[name] = compiled if kind is ValueKind.ROW_FILTER else None
            except RuleError as e:
                raise RuleError(f"Alias '@{name}': {e}") from None

        rules_compiled, features_by_rules = {}, {}
        for name, expr in rules.items():
            try:
                rule = compiler.compile_rule(expand_macros(expr, definitions))
                rules_compiled[name] = rule
                features_by_rules[name] = gene_ids(rule)
                # By value, so a column (written, or from `col@(...)`) can't
                # hide an alias name missing its '@'.
                values = {n.value for n in walk(rule) if isinstance(n, Name)}
                _check_not_alias_names(values, definitions)
            except RuleError as e:
                raise RuleError(f"Rule '{name}': {e}") from None
        needed_features = set().union(*features_by_rules.values())

        # Pick the group column: the default if present, else the first backup present.
        # (Don't mutate group_col_backups: its default is the shared module-level list.)
        if group_col is None:
            group_col = next(
                (c for c in [DEFAULT_GROUPBY_COLUMN, *group_col_backups] if c in df),
                None,
            )
        if group_col is None:
            raise RuleError(
                "No Group column: expected one of"
                f" {[DEFAULT_GROUPBY_COLUMN, *group_col_backups]}"
            )
        # Fill nulls in the group column from the remaining backups, in order.
        backups = [c for c in group_col_backups if c in df and c != group_col]
        if backups:
            df = df.with_columns(pl.coalesce(group_col, *backups).alias(group_col))

        rule_options = _parse_rule_options(df, label_col)
        _check_coverage_options(rule_options, df, label_col, group_col)
        df = _with_tiers(df, label_col)

        return cls(
            rules=rules_compiled,
            needed_features={item.upper() for item in needed_features},
            needed_features_raw=needed_features,
            features_by_rules=features_by_rules,
            df=df,
            rule_options=rule_options,
            functions=functions,
            _filters=filters,
            label_col=label_col,
            group_col=group_col,
        )


def find_label_column(columns: Sequence[str]) -> str:
    """The rule sheet's label column: the first of `name`, `label`, `gene_id` present."""
    for col in [DEFAULT_LABEL_COLUMN, *BACKUP_LABEL_COLUMNS]:
        if col in columns:
            return col
    raise RuleError(
        f"Rule sheet has no label column: expected one of"
        f" {[DEFAULT_LABEL_COLUMN, *BACKUP_LABEL_COLUMNS]}, found {list(columns)}"
    )


def _check_not_alias_names(genes: set[str], definitions: dict[str, Expr]) -> None:
    clashes = sorted(genes & definitions.keys())
    if clashes:
        raise RuleError(
            f"Gene ID(s) {', '.join(clashes)} match alias names but are written without '@'."
            " Gene IDs and alias names must differ; did you mean"
            f" {', '.join('@' + c for c in clashes)}?"
        )


def coverage_mode(rule_options: dict) -> str | None:
    """The rule's `coverage` option: "steps", "subunits", or None (present/absent)."""
    return rule_options.get("coverage")


def coverage_parts(expr: Expr, mode: str) -> tuple[Expr, ...]:
    """The parts coverage counts: a rule's top-level steps (`a, b, c`) for
    "steps", its top-level `&` parts for "subunits"; else the rule itself."""
    top = Steps if mode == "steps" else And
    return expr.parts if isinstance(expr, top) else (expr,)


def _check_coverage_options(
    rule_options: dict[str, dict],
    df: pl.DataFrame,
    label_col: str,
    group_col: str | None,
) -> None:
    for name, options in rule_options.items():
        mode = coverage_mode(options)
        if mode is not None and mode not in COVERAGE_MODES:
            raise RuleError(
                f"Rule '{name}': rule_options coverage must be one of"
                f" {', '.join(COVERAGE_MODES)}, got {mode!r}"
            )
    if not group_col or group_col not in df.columns:
        return
    # A heatmap group shows one kind of value, so its rules must agree.
    named = df.select(label_col, group_col).drop_nulls(label_col)
    for (group,), frame in named.group_by(group_col, maintain_order=True):
        by_mode: dict[str, list[str]] = {}
        for label in frame[label_col]:
            mode = coverage_mode(rule_options.get(label, {})) or "present/absent"
            by_mode.setdefault(mode, []).append(label)
        if len(by_mode) > 1:
            details = "; ".join(
                f"{m}: {', '.join(ls[:5])}" for m, ls in by_mode.items()
            )
            raise RuleError(
                f"Rules in group '{group}' must all use the same rule_options coverage."
                f" Found {details}"
            )


def _with_tiers(df: pl.DataFrame, label_col: str) -> pl.DataFrame:
    """Check each rule's Rule Tier, adding an empty tier column to a sheet without one.
    Tiers on alias rows are ignored, so a rule can be switched off by making it an alias."""
    if TIER_COLUMN not in df.columns:
        return df.with_columns(pl.lit(None, dtype=pl.String).alias(TIER_COLUMN))
    tier = pl.col(TIER_COLUMN).cast(pl.String).str.strip_chars().replace("", None)
    df = df.with_columns(tier)
    bad = df.filter(
        pl.col(label_col).is_not_null()
        & ~pl.col(TIER_COLUMN).str.contains(r"^[A-Z]$").fill_null(True)
    )
    if not bad.is_empty():
        details = ", ".join(
            f"'{name}': {tier!r}"
            for name, tier in bad.select(label_col, TIER_COLUMN).rows()
        )
        raise RuleError(
            f"A tier must be one uppercase letter (A is most trusted). Found {details}"
        )
    return df


def _parse_rule_options(df: pl.DataFrame, label_col: str) -> dict[str, dict]:
    """Read the optional `rule_options` column (JSON per rule) into a dict by rule name."""
    if "rule_options" not in df.columns:
        return {}
    options = {}
    rows = df.select(label_col, "rule_options").drop_nulls()
    for name, raw in zip(rows[label_col], rows["rule_options"]):
        try:
            options[name] = json.loads(raw)
        except (json.JSONDecodeError, TypeError) as e:
            raise RuleError(
                f"Invalid rule_options JSON for rule '{name}': {raw}"
            ) from e
        if not isinstance(options[name], dict):
            raise RuleError(f"rule_options for rule '{name}' must be a JSON object")
    return options


def load_rules(
    rules_path: str | Path | None = None,
    rules: pl.LazyFrame = None,
    label_col: str = "name",
    alias_col: str = "alias",
    rules_col: str = "rule",
    common_rules: pl.LazyFrame = None,
    common_rules_path: str | Path | None = None,
) -> tuple[dict[str, Expr], dict[str, Expr], pl.DataFrame]:
    """
    Assumes TSV has at least a label column (`label_col`, e.g. name).
    Convention used here:
      - if `name` is non-empty: this is an OUTPUT RULE whose expression is in `rule`;
        with no `rule` column, or an empty `rule`, the label itself is the rule
      - if `name` is empty and `alias` is non-empty: this is a DEFINITION macro: alias := rule
    If your file uses a slightly different convention, adjust this function only.

    Returns (definitions, rules, df). `df` is the cleaned rules table; its rule
    column holds the raw rule strings, the parsed expressions are in the dicts.
    """
    assert (rules_path is not None) != (rules is not None), (
        "Either rules_path or rules DataFrame must be provided, but not both."
    )
    lf = _scan_rules_tsv(rules_path) if rules_path else rules

    if common_rules_path:
        clf = _scan_rules_tsv(common_rules_path)
    else:
        clf = common_rules

    cols = set(lf.collect_schema().names())
    if label_col not in cols:
        raise ValueError(
            f"Rule sheet is missing its label column {label_col!r}. Found: {sorted(cols)}"
        )
    if rules_col not in cols:
        lf = lf.with_columns(pl.lit(None, dtype=pl.String).alias(rules_col))

    if not (alias_col and alias_col in cols):
        alias_col = alias_col or "alias"
        lf = lf.with_columns(pl.lit(None, dtype=pl.String).alias(alias_col))

    if clf is not None:
        # Common rules always use name/alias/rule; map them onto this sheet's columns.
        clf = clf.with_columns(
            pl.col("rule").alias(rules_col),
            pl.col("name").alias(label_col),
            pl.col("alias").alias(alias_col),
        )
        lf = pl.concat([lf, clf], how="diagonal_relaxed")

    # Clean up text lazily, then materialize exactly once. Every collect() re-runs the
    # whole plan (CSV scan, concat, ...), so we build everything below from this one frame.
    df = (
        lf.with_columns(pl.col(label_col, alias_col, rules_col).cast(pl.String))
        # Strip stray whitespace users may have left around labels, aliases and rules,
        .with_columns(pl.col(label_col, alias_col, rules_col).str.strip_chars())
        # then treat empty cells (including whitespace-only ones) as missing.
        .with_columns(pl.col(pl.String).replace("", None))
        # A rule with no expression is its own label (e.g. a Gene ID).
        .with_columns(pl.col(rules_col).fill_null(pl.col(label_col)))
        .collect()
    )

    labels = df.get_column(label_col).drop_nulls()
    duplicate_labels = labels.filter(labels.is_duplicated()).unique().sort()
    if len(duplicate_labels):
        raise RuleError(
            f"Rule column '{label_col}' needs to be unique."
            f" Duplicate labels: {duplicate_labels.to_list()}"
        )

    # Parse each distinct rule string once (aliases are often reused across sheets).
    parser = _get_parser()
    parsed = {
        s: _parse_rule_expr(parser, s)
        for s in df.get_column(rules_col).drop_nulls().unique()
    }

    def rules_keyed_by(key_col: str) -> dict[str, Expr]:
        keyed = df.select(key_col, rules_col).drop_nulls(key_col)
        result = {}
        for key, rule in keyed.iter_rows():
            if rule is None:
                raise RuleError(f"Alias '@{key}' needs a rule expression")
            result[key] = parsed[rule]
        return result

    return rules_keyed_by(alias_col), rules_keyed_by(label_col), df


def expand_macros(expr: Expr, definitions: dict[str, Expr]) -> Expr:
    """Replace every `@alias` in `expr` by its definition, recursively. Each
    expansion is kept as an `AliasRef`, so messages can name the alias."""
    stack: list[str] = []  # aliases being expanded, to detect cycles

    def expand(expr: Expr) -> Expr:
        if not isinstance(expr, Alias):
            return expr.with_children(tuple(expand(c) for c in expr.children()))
        name = expr.value
        if name not in definitions:
            raise RuleError(f"Undefined alias: @{name}")
        if name in stack:
            raise RuleError(f"Cycle detected: {' -> '.join(stack + [name])}")
        stack.append(name)
        body = expand(definitions[name])
        stack.pop()
        return AliasRef(name, body)

    return expand(expr)


def prepare_present_map_df(
    df: pl.DataFrame | pl.LazyFrame,
    count_col: str,
    besthit_cols: list[str],
    needed_features: set[str],
    additional_cols: list[str] | None = None,
    group_col: str | None = None,
    parsers: Mapping[str, Callable[[str], pl.Expr]] | None = None,
):
    """Long table of (index cols, hit, additional cols): one row per gene and
    rule identifier it was annotated with, keeping only identifiers in
    `needed_features`. A `column@id` there keeps only `id`'s hits in that
    column (or computed column), matched to `column` regardless of case, as
    `needed_features` are uppercase. A column in `parsers` is read by its
    parser there, as text, in place of how `parse_ids` reads it.

    Each annotation column becomes its own lazy branch (split into ids, then
    exploded), so columns are processed in parallel and never multiply each
    other's rows. Everything is collected once at the end.
    """
    additional_cols = additional_cols or []
    parsers = parsers or {}
    index_cols = [count_col, group_col] if group_col else [count_col]
    keep_cols = [*index_cols, *additional_cols]
    hit_col = "hit"

    columns = df.collect_schema().names()
    hit_cols = [col for col in besthit_cols if col in columns]
    hit_cols += [
        col
        for col in id_columns(columns)
        if col not in hit_cols and col not in keep_cols
    ]
    if not hit_cols:
        return (
            df.lazy()
            .select(
                *index_cols,
                pl.lit(None, dtype=pl.String).alias(hit_col),
                *additional_cols,
            )
            .limit(0)
            .collect()
        )

    # A user's parser needn't know that a column of numeric ids loads as numbers.
    lf = df.lazy().with_columns(
        pl.col(col).cast(pl.String) for col in parsers if col in columns
    )

    def hits_from(name: str, *cols: str) -> pl.LazyFrame:
        """Explode each column's ids; with several columns, pair every id of one
        with every id of the next. `_column` is `name`, uppercase."""
        out = lf.select(
            *keep_cols,
            *(parse_ids(col, parsers.get(col)).alias(col) for col in cols),
        )
        for col in cols:
            out = out.explode(col, empty_as_null=True)
        if len(cols) == 1:
            out = out.rename({cols[0]: hit_col})
        else:
            hit = pl.concat_str(cols, separator=";").alias(hit_col)
            out = out.select(*keep_cols, hit)
        return out.with_columns(_column=pl.lit(name.upper()))

    sources_by_column = {col: (col,) for col in hit_cols} | {
        name: sources
        for name, sources in COMPUTED_COLUMNS.items()
        if all(col in hit_cols for col in sources)
    }
    branches = [hits_from(name, *cols) for name, cols in sources_by_column.items()]

    # Rule identifiers, keyed the same way as annotation identifiers below;
    # `_scope` is the column of a `column@id`, null for one found in any column.
    features = sorted(needed_features)
    parts = [f.rpartition("@") for f in features]
    needed = pl.LazyFrame(
        {
            hit_col: features,
            "_scope": [
                column.split(SCOPE_SEPARATOR) if column else None
                for column, _, _ in parts
            ],
            "_match_id": [value for _, _, value in parts],
        },
        schema={
            hit_col: pl.String,
            "_scope": pl.List(pl.String),
            "_match_id": pl.String,
        },
    ).with_columns(_match_id=match_key(pl.col("_match_id")))
    # One row per column a scoped identifier is looked up in (`a+b@id`).
    needed = needed.explode("_scope")

    return (
        pl.concat(branches, how="vertical_relaxed")
        .drop_nulls()
        .with_columns(_match_id=match_key(pl.col(hit_col)))
        .drop(hit_col)
        # Keep only identifiers the rules ask for, from the column a `column@id`
        # names. The join restores `hit` using the rule's spelling, including any
        # EC: prefix. One join, then a filter: joining these hits a second time
        # (scoped and unscoped apart) held them all in memory, 10x the peak.
        .join(needed, on="_match_id", how="inner")
        .filter(pl.col("_scope").is_null() | (pl.col("_scope") == pl.col("_column")))
        .select(*index_cols, hit_col, *additional_cols)
        # Multiple columns can match the same rule identifier; count each gene once.
        .unique()
        .collect()
    )


def build_present_map(
    df: pl.DataFrame,
    sample_col: str,
    needed_features: set[str],
    sample_names: list[str],
) -> dict[str, np.ndarray]:
    """Hit counts per needed (uppercase) Gene ID, one value per sample.

    Only Gene IDs with a hit get an array: the Evaluator reads a missing one as
    all zero, and at the gene level most Gene IDs have no hit among a genome's genes.
    """
    df = df.drop_nulls(subset=sample_col)
    sample_index = {s: i for i, s in enumerate(sample_names)}
    present_map: dict[str, np.ndarray] = {}
    for (hit,), sub in df.group_by("hit"):
        if hit not in needed_features:
            continue
        arr = present_map[hit] = np.zeros(len(sample_names))
        for name, count in sub[sample_col].value_counts().iter_rows():
            arr[sample_index[name]] = count
    return present_map


class Evaluator:
    """Evaluates compiled rules for a set of samples.

    Args:
        samples: sample names, in output order.
        present_map: hit counts per (uppercase) gene ID, one value per sample.
        sample_col: name of the sample column in `annotations`.
        annotations: annotation rows, for functions that read rows (`Rows`).
        hits: one row per gene and Gene ID (`prepare_present_map_df`), with
            `sample_col`, for gene groups `{...}`.
        held_genes: the genes of each part that `_gives_genes`, when already
            found (as `Evaluator.held_genes` gives them); else found from `hits`.
    """

    def __init__(
        self,
        samples: list[str],
        present_map: dict[str, np.ndarray],
        sample_col: str,
        annotations: pl.DataFrame | pl.LazyFrame | None,
        hits: pl.DataFrame | None = None,
        held_genes: Callable[[Expr], pl.DataFrame] | None = None,
    ):
        self.samples = samples
        self.hits = hits
        self.present_map = present_map
        self.annotations = annotations
        self.columns = (
            set(annotations.collect_schema().names())
            if annotations is not None
            else None
        )
        self.sample_col = sample_col
        self._no_hits = np.zeros(len(samples))
        self._sample_index = {s: i for i, s in enumerate(samples)}
        self._all_rows = (
            Rows(annotations, sample_col, samples) if annotations is not None else None
        )
        # Per-instance cache. `functools.cache` on the method itself would be one
        # cache shared by the whole class, keeping every Evaluator (and its
        # annotations DataFrame) alive for the life of the process.
        self.evaluate = functools.cache(self._evaluate)
        self.held_genes = held_genes or functools.cache(self._held_genes)

    def _evaluate(self, expr: Expr) -> np.ndarray:
        """Per-sample value of a compiled rule: hit counts or True/False."""
        if _gives_genes(expr):
            # Not `Rows.per_sample`: polars' overhead, at the gene level
            # once per genome and group, took most of the run.
            counts = np.zeros(len(self.samples))
            genes = self.held_genes(expr)[self.sample_col]
            for sample, n in genes.value_counts().iter_rows():
                counts[self._sample_index[sample]] = n
            return counts
        match expr:
            case Name():
                return self.present_map.get(str(expr).upper(), self._no_hits)
            case Not(part=part):
                return np.logical_not(self.evaluate(part))
            case Combination(parts=parts):
                stacked = np.stack([self.evaluate(p) for p in parts], axis=1)
                return (
                    np.all(stacked, axis=1)
                    if expr.needs_all
                    else np.any(stacked, axis=1)
                )
            case BoundCall() | PipeChain():
                return self._summarize(expr)
        raise RuleError(f"Can't evaluate {expr} per sample")

    def _summarize(self, expr: BoundCall | PipeChain) -> Any:
        """The checked result of a call, on the rows left by the pipe before it."""
        if isinstance(expr, BoundCall):
            rows = self._rows(expr) if expr.function.rows_param else None
            return self._call(expr, rows)
        rows = self._rows(expr)
        for row_filter in expr.parts[:-1]:
            rows = rows.filter(self.row_filter(row_filter))
        return self._call(expr.parts[-1], rows)

    def _held_genes(self, expr: Expr) -> pl.DataFrame:
        """The genes that made `expr`, which `_gives_genes`, hold: one row per
        gene, as `_group_genes` gives them."""
        if isinstance(expr, GeneGroup):
            return self._group_genes(expr)
        return (
            self._summarize(expr)
            .group_by(self._gene_key)
            .agg(_hits=pl.col("hits").explode().drop_nulls().unique().sort())
        )

    @property
    def _gene_key(self) -> list[str]:
        """The columns naming one gene of one sample."""
        return list(dict.fromkeys([self.sample_col, "genome", "query_id"]))

    def contributions(
        self, expr: Expr, where: np.ndarray
    ) -> Iterator[tuple[Expr, np.ndarray]]:
        """(Gene ID or part that `_gives_genes`, samples where its Hits made
        `expr` true), on the samples `where` `expr` holds. A `|` part contributes
        where it is true, `&` parts and steps where all are, a call the genes it
        gives, or else all it contains; `not(...)`, row filters and other pipes
        contribute nothing."""
        if _gives_genes(expr):
            yield expr, where & self.evaluate(expr).astype(bool)
            return
        match expr:
            case Name():
                yield expr, where & self.evaluate(expr).astype(bool)
            case Or(parts=parts):
                for p in parts:
                    yield from self.contributions(
                        p, where & self.evaluate(p).astype(bool)
                    )
            case Combination(parts=parts):
                for p in parts:
                    yield from self.contributions(p, where)
            case BoundCall():
                # A user function's meaning is unknown: all it contains counts.
                where = where & self.evaluate(expr).astype(bool)
                for p in expr.children():
                    yield from self._everything(p, where)

    def _everything(
        self, expr: Expr, where: np.ndarray
    ) -> Iterator[tuple[Expr, np.ndarray]]:
        """Every Gene ID and part that `_gives_genes` in `expr` outside
        `not(...)`, where it is true and `where`."""
        if isinstance(expr, Name) or _gives_genes(expr):
            yield expr, where & self.evaluate(expr).astype(bool)
        elif not isinstance(expr, Not):
            for child in expr.children():
                yield from self._everything(child, where)

    def _group_genes(self, group: GeneGroup) -> pl.DataFrame:
        """The genes satisfying `group`: one row per gene, with the sample
        column and `_hits`, the group's Gene IDs that made it hold for the
        gene (uppercase): not those under `not(...)`, nor a false `|` part's."""
        if self.hits is None:
            raise RuleError(f"{group} tests genes, but no Hits were given")
        key = self._gene_key
        ids = {str(n).upper() for n in walk(group.part) if isinstance(n, Name)}
        # Only the group's own Hits: a small table, never a second join of all.
        genes = (
            self.hits.lazy()
            .filter(pl.col("hit").is_in(ids))
            .group_by(key)
            .agg(_hits=pl.col("hit").unique().sort())
        )
        if group.reads_rows:
            # A gene can be on several rows (one per sample): any row will do.
            rows = self._rows(group).source.lazy()
            how = "inner" if _needs_gene_id(group.part) else "left"
            genes = rows.join(genes, on=key, how=how).with_columns(
                pl.col("_hits").fill_null([])
            )
        held = [
            pl.when(where).then(pl.lit(gene_id))
            for gene_id, where in self._held_by(group.part, pl.lit(True))
        ]
        return (
            genes.filter(self.gene_filter(group.part))
            .with_columns(
                _hits=pl.concat_list(held) if held else pl.lit([], pl.List(pl.String))
            )
            .group_by(key)
            .agg(pl.col("_hits").explode().drop_nulls().unique().sort())
            .collect()
        )

    def _held_by(self, expr: Expr, where: pl.Expr) -> list[tuple[str, pl.Expr]]:
        """(Gene ID, rows where it helps `expr` hold) of a gene group's inside,
        on rows where `expr` holds (`where`). `not(...)` and row filters
        hold by no Gene ID; a `|` part only where it holds itself."""
        match expr:
            case Name():
                return [(str(expr).upper(), where)]
            case Or(parts=parts):
                return [
                    held
                    for p in parts
                    for held in self._held_by(p, where & self.gene_filter(p))
                ]
            case And(parts=parts):
                return [held for p in parts for held in self._held_by(p, where)]
        return []

    def gene_filter(self, expr: Expr) -> pl.Expr:
        """The Polars expression of the inside of a gene group, on rows with
        `_hits`, the gene's Gene IDs."""
        match expr:
            case Name():
                return pl.col("_hits").list.contains(str(expr).upper())
            case Not(part=part):
                return ~self.gene_filter(part)
            case And(parts=parts) | Or(parts=parts):
                combine = operator.and_ if expr.needs_all else operator.or_
                return functools.reduce(combine, (self.gene_filter(p) for p in parts))
        return self.row_filter(expr)

    def _rows(self, expr: Expr) -> Rows:
        """All annotation rows, for `expr` that reads them."""
        if self._all_rows is None:
            raise RuleError(
                f"{expr} reads annotation rows, but no annotations were given"
            )
        return self._all_rows

    def row_filter(self, expr: Expr) -> pl.Expr:
        """The Polars expression of a compiled row filter."""
        match expr:
            case BoundCall():
                # An empty cell doesn't match, so not(...) keeps its row
                # instead of dropping it as null.
                return self._call(expr, None).fill_null(False)
            case Not(part=part):
                return ~self.row_filter(part)
            case And(parts=parts) | Or(parts=parts):
                combine = operator.and_ if expr.needs_all else operator.or_
                return functools.reduce(combine, (self.row_filter(p) for p in parts))
        raise RuleError(f"{expr} is not a row filter")

    def gene_set(self, expr: Expr) -> GeneSet:
        """Hit counts of each part of a gene set."""
        parts = gene_set_parts(expr)
        counts = np.stack(
            [np.asarray(self.evaluate(p), dtype=float) for p in parts], axis=1
        )
        return GeneSet(_read_only(counts), tuple(str(p) for p in parts))

    def gene_set_genes(self, expr: Steps) -> GeneSetGenes:
        """The genes holding each part, a gene group, of a gene set."""
        genes = pl.concat(
            self.held_genes(p).rename({"_hits": "hits"}).with_columns(part=pl.lit(i))
            for i, p in enumerate(expr.parts)
        )
        return GeneSetGenes(genes, tuple(str(p.part) for p in expr.parts))

    def coverage(self, expr: Expr, mode: str) -> pl.DataFrame:
        """How much of a rule is present per sample (rule_options `coverage`).

        "steps" counts the rule's top-level steps (`a, b, c`); "subunits" its
        top-level `&` parts. A rule of another shape counts as one part. (The
        mode was checked when the rules were loaded.)
        """
        parts = coverage_parts(expr, mode)
        present = np.stack(
            [np.asarray(self.evaluate(p)).astype(bool) for p in parts], axis=1
        )
        df = pl.DataFrame(
            {
                mode: present.shape[1],
                f"{mode}_present": present.sum(axis=1),
                self.sample_col: self.samples,
            }
        )
        return df.with_columns(
            coverage_percentage=pl.col(f"{mode}_present") / pl.col(mode)
        )

    def _call(self, call: BoundCall, rows: Rows | None):
        function = call.function
        values = {
            param.name: (
                tuple(self._argument(call, param, v) for v in value)
                if param.variadic
                else self._argument(call, param, value)
            )
            for param, value in zip(function.params, call.args)
        }
        if function.rows_param:
            values[function.rows_param] = rows
        try:
            result = function(values)
        except RuleError:
            raise
        except Exception as e:
            raise RuleError(
                f"{call}: {function.name}() failed ({function.source}):"
                f" {type(e).__name__}: {e}"
            ) from e
        return self._checked(call, result)

    def _argument(self, call: BoundCall, param: Param, value: Any) -> Any:
        # Per-sample values are shared (cached, and the caller's present_map),
        # so functions get read-only views: an in-place change can't leak.
        match param.kind:
            case ArgKind.PER_SAMPLE:
                return _read_only(self.evaluate(value))
            case ArgKind.GENE_SET:
                return self.gene_set(value)
            case ArgKind.GENE_SET_GENES:
                return self.gene_set_genes(value)
            case ArgKind.ROW_FILTER:
                return self.row_filter(value)
            case ArgKind.COLUMN:
                if self.columns is not None and value not in self.columns:
                    # Unreachable through evaluate(), which prunes rules first.
                    raise RuleError(
                        f"Missing column '{value}' for {call.function.name}():"
                        " the annotations don't have it"
                    )
                return value
        return value

    def _checked(self, call: BoundCall, result: Any) -> Any:
        """Check a function's result against its return hint, and say what's
        wrong (and how to fix the function) if they don't match."""
        function = call.function
        n = len(self.samples)
        hint = "RowFilter" if function.returns is ValueKind.ROW_FILTER else "PerSample"
        declared = f"{function.name}() has the return hint {hint} ({function.source}) but returned"
        if function.returns is ValueKind.ROW_FILTER:
            if isinstance(result, pl.Expr):
                return result
            raise RuleError(
                f"{declared} {_describe(result)}. A row filter is a Polars expression"
                " giving True/False per annotation row, e.g. pl.col(col) > 1."
            )
        if function.returns_genes:
            return self._checked_genes(
                result,
                f"{function.name}() has the return hint Genes"
                f" ({function.source}) but returned",
            )
        if isinstance(result, pl.Expr):
            raise RuleError(
                f"{declared} a Polars expression, which is a row filter. If it is a filter,"
                f" give it the return hint RowFilter and name it 'filter_{function.name}';"
                f" otherwise return one value per sample (an array of length {n})."
            )
        values = np.asarray(result)
        if values.shape != (n,):
            raise RuleError(
                f"{declared} {_describe(result)}; expected one value per sample"
                f" (an array of length {n})."
            )
        if values.dtype.kind not in "biuf":
            raise RuleError(
                f"{declared} values of type {values.dtype}; expected numbers or True/False."
            )
        # numpy reads NaN as True, so a NaN would silently count as present.
        if values.dtype.kind == "f" and np.isnan(values).any():
            bad = ", ".join(str(s) for s in np.asarray(self.samples)[np.isnan(values)])
            raise RuleError(
                f"{declared} NaN for sample {bad}; expected numbers or True/False."
                " A NaN is usually a calculation on missing values."
            )
        return values

    def _checked_genes(self, result: Any, declared: str) -> pl.DataFrame:
        if not isinstance(result, pl.DataFrame):
            raise RuleError(
                f"{declared} {_describe(result)}; expected the rows of a"
                " GeneSetGenes' `genes` that made it hold (a Polars DataFrame)."
            )
        needed = [*self._gene_key, "hits"]
        if missing := [c for c in needed if c not in result.columns]:
            raise RuleError(
                f"{declared} genes without the column {', '.join(missing)}; keep"
                " every column of a GeneSetGenes' `genes`."
            )
        unknown = set(result[self.sample_col]) - self._sample_index.keys()
        if unknown:
            raise RuleError(
                f"{declared} genes of unknown samples:"
                f" {', '.join(sorted(map(str, unknown)))}."
            )
        return result


@contextlib.contextmanager
def _in_rule(name: str):
    """Prefix errors raised while evaluating a rule with the rule's name. The
    original cause (e.g. an error inside a user function) stays attached."""
    try:
        yield
    except RuleError as e:
        raise RuleError(f"Rule '{name}': {e}") from (e.__cause__ or e)


def _describe(value: Any) -> str:
    """A short description of a function's result, for messages."""
    if isinstance(value, pl.Expr):
        return "a Polars expression"
    if np.isscalar(value) or value is None:
        return f"a single value ({value!r})"
    shape = getattr(value, "shape", None)
    if shape is not None:
        return f"{type(value).__name__} of shape {shape}"
    return type(value).__name__


def _read_only(values: np.ndarray) -> np.ndarray:
    view = np.asarray(values).view()
    view.flags.writeable = False
    return view


def should_include(options: dict, available_columns: set[str]) -> bool:
    condition = options.get("include_when", {})

    present = set(condition.get("all_columns_present", []))
    absent = set(condition.get("all_columns_absent", []))

    return present <= available_columns and absent.isdisjoint(available_columns)


def _call_columns(call: BoundCall) -> set[str]:
    """The annotation columns a call reads: its `Column` arguments and the
    columns its function declares with `needs_columns`."""
    named = set(call.function.needs_columns)
    for param, value in zip(call.function.params, call.args):
        if param.kind is ArgKind.COLUMN:
            named.update(value if param.variadic else (value,))
    return named


def _missing_columns(node: Expr, columns: set[str]) -> set[str]:
    """The annotation columns `node` itself needs that are not in `columns`. A
    gene ID scoped to several columns needs any one of them, as `a | b` does."""
    if isinstance(node, BoundCall):
        return _call_columns(node) - columns
    if isinstance(node, Name) and node.qualifier:
        needs = [set(COMPUTED_COLUMNS.get(c, (c,))) for c in node.columns]
        if not any(sources <= columns for sources in needs):
            return set().union(*needs) - columns
    return set()


def prune(expr: Expr, columns: set[str]) -> tuple[Expr | None, set[str]]:
    """`expr` for annotations with `columns`, without the `a | b` parts that
    need a column it lacks; or None and the missing columns, when `expr` itself
    needs one. Everything else needs all its parts, and a function call every
    column anywhere in its arguments: dropping a gene list member would change
    what `percent` is a percentage of."""
    if isinstance(expr, (BoundCall, Name)):
        missing = set().union(*(_missing_columns(node, columns) for node in walk(expr)))
        return (None, missing) if missing else (expr, set())
    pruned = [prune(child, columns) for child in expr.children()]
    kept = tuple(part for part, _ in pruned if part is not None)
    missing = set().union(*(lacking for _, lacking in pruned))
    if isinstance(expr, Or) and kept:
        return expr.with_children(kept), set()
    if missing:
        return None, missing
    return expr.with_children(kept), set()


def _available_rules(compiled: CompiledRules, columns: set[str]) -> dict[str, Expr]:
    """The rules to evaluate on annotations with `columns`, each without its
    `|` parts that need a missing column. Rules whose `include_when` fails are
    left out; so are rules that still need a missing column, with a warning,
    since a misspelled column name omits its rule too."""
    available, omitted = {}, {}
    for name, expr in compiled.rules.items():
        if not should_include(compiled.rule_options.get(name, {}), columns):
            continue
        pruned, missing = prune(expr, columns)
        if pruned is None:
            omitted.setdefault(", ".join(sorted(missing)), []).append(name)
        else:
            available[name] = pruned
    for missing, names in omitted.items():
        logger.warning(
            "Omitted %d rules, the annotations lack %s: %s",
            len(names),
            missing,
            ", ".join(names),
        )
    return available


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


def evaluate(
    compiled: CompiledRules,
    hits: pl.DataFrame,
    annotations: pl.DataFrame | pl.LazyFrame,
    level: EvaluationLevel,
    genomes_or_samples: list[str],
    *,
    group_col: str | None = None,
    label_col: str | None = None,
    additional_cols: list[str] | None = None,
    abundance_col: str | None = None,
    gene_abundances: pl.DataFrame | None = None,
) -> RuleResults:
    """Evaluate every rule of `compiled` at an Evaluation Level.

    Args:
        hits: one row per (gene, Gene ID it was annotated with), as made by
            `prepare_present_map_df`: `query_id`, `genome`, `hit` (uppercase),
            plus `sample` and `abundance_col` when a mapping file is used.
        annotations: the annotation rows, for rules that read rows. Has a
            `genome` column, a `sample` column at the sample level, and
            `query_id` at the gene level.
        level: "genome" or "sample": one result per genome or sample, the rule's
            Presence (or Coverage), with abundance when `abundance_col` is given.
            "gene": each gene is evaluated, and the result is one row per rule
            with a `gene_count` struct: per genome (one field each), the number
            of its genes where the rule holds.
        genomes_or_samples: the genomes (at the gene and genome levels) or
            samples to report, in output order.
        group_col, label_col: the sheet's Group and label columns; default to
            the ones `compiled` found.
        abundance_col: column of `hits` holding the abundance to sum per rule
            (genome and sample levels only).
        gene_abundances: gene level only: `query_id` or `genome`, then one column
            per sample. Adds an `abundance` struct column, one field per sample:
            the summed abundance of the genes where the rule holds, over all
            genomes.

    Returns:
        One frame per Group. Rules left out by their `include_when` are absent;
        a Group with no rules left is absent.
    """
    if level not in EVALUATION_LEVELS:
        raise ValueError(f"level must be one of {EVALUATION_LEVELS}, got {level!r}")
    group_col = group_col or compiled.group_col
    label_col = label_col or compiled.label_col
    if group_col is None or group_col not in compiled.df.columns:
        raise RuleError(
            f"Rule sheet has no Group column {group_col!r}: expected one of"
            f" {[DEFAULT_GROUPBY_COLUMN, *BACKUP_GROUPBY_COLUMNS]}"
        )
    if level == "gene":
        if abundance_col:
            raise ValueError("abundance_col is not supported at the gene level")
        check_gene_level(compiled)
        return _evaluate_genes(
            compiled,
            hits,
            annotations,
            genomes_or_samples,
            group_col,
            label_col,
            additional_cols,
            gene_abundances,
        )
    if gene_abundances is not None:
        raise ValueError("gene_abundances is only supported at the gene level")
    present_map = build_present_map(
        hits, level, compiled.needed_features, genomes_or_samples
    )
    return _evaluate_units(
        compiled,
        genomes_or_samples,
        present_map,
        annotations,
        group_col=group_col,
        label_col=label_col,
        sample_col=level,
        additional_cols=additional_cols,
        anno_df=hits if abundance_col else None,
        value_col=abundance_col,
        hits=hits,
    )


def check_gene_level(compiled: CompiledRules) -> None:
    """Coverage is only reported at the genome or sample level, so a rule asking
    for it can't be evaluated at the gene level."""
    for name, options in compiled.rule_options.items():
        if coverage_mode(options):
            raise RuleError(
                f"Rule '{name}': rule_options coverage is only reported at the"
                " genome or sample level, not the gene level (summarize)"
            )


def _rules_by_group(
    compiled: CompiledRules, group_col: str, label_col: str, rules: dict[str, Expr]
):
    """(group, rule names) in sheet order, keeping only the names in `rules`."""
    named = compiled.df.drop_nulls(subset=[label_col])
    missing = named.filter(pl.col(group_col).is_null())[label_col]
    if len(missing):
        raise RuleError(
            "Group column, and backup group columns contain no entries! Make sure each"
            f" row for the group column contains values. Rule names with null group"
            f" columns: {', '.join(missing)}"
        )
    for (group,), frame in named.group_by(group_col, maintain_order=True):
        yield (
            group,
            [rn for rn in frame[label_col] if rn in rules],
        )


def _with_rule_columns(
    df: pl.DataFrame,
    compiled: CompiledRules,
    group_col: str,
    label_col: str,
    additional_cols: list[str] | None,
) -> pl.DataFrame:
    """Add each rule's Group (and `additional_cols`) from the sheet."""
    return df.join(
        compiled.df.select(label_col, group_col, *(additional_cols or [])),
        on=label_col,
    )


def _any_gene_id(expr: Expr) -> set[str] | None:
    """The uppercase Gene IDs of a rule that holds for a gene carrying any of
    them (one Gene ID, or Gene IDs joined by `|`); None for any other rule."""
    match expr:
        case Name():
            return {str(expr).upper()}
        case Or(parts=parts):
            ids = [_any_gene_id(p) for p in parts]
            return None if any(i is None for i in ids) else set().union(*ids)
    return None


def _count_any_of(
    any_of: dict[str, set[str]],
    hits: pl.DataFrame,
    genes: pl.DataFrame,
    genomes: list[str],
    samples: list[str],
    sums: dict[str, np.ndarray],
) -> dict[str, list[int]]:
    """Gene Counts per genome of the rules in `any_of` (rule: its Gene IDs),
    adding their genes' abundances to `sums`. From the Hits at once, as the
    Evaluator would find gene by gene: a gene counts once however many of the
    rule's Gene IDs it carries."""
    counts = {rn: [0] * len(genomes) for rn in any_of}
    if not any_of:
        return counts
    pairs = pl.DataFrame(
        [(rn, i) for rn, ids in any_of.items() for i in ids],
        schema={"rule": pl.String, "hit": pl.String},
        orient="row",
    )
    held = (
        hits.join(pairs, on="hit")
        .select("rule", "genome", "query_id")
        .drop_nulls()
        .unique()
    )
    index = {g: i for i, g in enumerate(genomes)}
    for rn, genome, n in held.group_by("rule", "genome").len().iter_rows():
        counts[rn][index[genome]] = n
    if samples:
        # One row per annotation row; a gene's abundance is the same on each.
        genes = genes.unique(["query_id", "genome"], keep="first", maintain_order=True)
        gene_abundance = genes.select(pl.col(samples).cast(pl.Float64)).to_numpy()
        rows = genes.select("query_id", "genome").with_row_index("row")
        by_rule = held.join(rows, on=["query_id", "genome"]).group_by("rule").agg("row")
        for rn, gene_rows in by_rule.iter_rows():
            sums[rn] += gene_abundance[gene_rows].sum(axis=0)
    return counts


def _evaluate_genes(
    compiled: CompiledRules,
    hits: pl.DataFrame,
    annotations: pl.DataFrame | pl.LazyFrame,
    genomes: list[str],
    group_col: str,
    label_col: str,
    additional_cols: list[str] | None,
    abundances: pl.DataFrame | None,
) -> RuleResults:
    """Gene Counts: evaluate each gene, then count per genome the genes where
    the rule holds; with `abundances`, also sum those genes' abundance per
    sample. One genome at a time, so the per-gene arrays stay small (all genes
    at once would need genes x Gene IDs values)."""
    annotations = annotations.lazy()
    rules = _available_rules(compiled, set(annotations.collect_schema().names()))
    groups = list(_rules_by_group(compiled, group_col, label_col, rules))
    genes = annotations.select("query_id", "genome")
    samples = abundances.columns[1:] if abundances is not None else []
    if abundances is not None:
        # Keyed by query_id or genome; a gene the mapping file lacks is 0.
        genes = genes.join(
            abundances.lazy(),
            on=abundances.columns[0],
            how="left",
            maintain_order="left",
        ).with_columns(pl.col(samples).fill_null(0))
    genes = genes.collect()
    genes_by_genome = genes.partition_by("genome", as_dict=True)
    # Hits may be shared by several sheets; keep only this sheet's Gene IDs.
    hits = hits.filter(pl.col("hit").is_in(compiled.needed_features))
    hits_by_genome = hits.partition_by("genome", as_dict=True)
    no_hits = hits.clear()

    names = [rn for _, group_names in groups for rn in group_names]
    # Per rule, abundance per sample summed over genomes as they are evaluated:
    # a vector per (genome, rule) would need genomes x rules x samples values.
    sums = {rn: np.zeros(len(samples)) for rn in names}
    any_of = {rn: ids for rn in names if (ids := _any_gene_id(rules[rn])) is not None}
    counts = _count_any_of(any_of, hits, genes, genomes, samples, sums)
    evaluated = {rn: [] for rn in names if rn not in any_of}
    # The genes of each part that gives them (a gene group, a `cluster`) found
    # once for every genome: once per genome took minutes for a few hundred
    # groups, and a gene on its own has no neighbours. Keyed by genome; None: no genes.
    parts = {rn: list(_parts_giving_genes(rules[rn])) for rn in evaluated}
    present_map = {}
    if any(_returns_genes(part) for found in parts.values() for part in found):
        present_map = build_present_map(
            hits, "genome", compiled.needed_features, genomes
        )
    whole = Evaluator(genomes, present_map, "genome", annotations, hits)
    held_genes = {}
    for rn in evaluated:
        for part in parts[rn]:
            if part not in held_genes:
                with _in_rule(rn):
                    found = whole.held_genes(part)
                held_genes[part] = found.partition_by("genome", as_dict=True)
                held_genes[part][None] = found.clear()
    for genome in genomes if evaluated else ():
        genome_genes = genes_by_genome.get((genome,), genes.clear())
        gene_names = genome_genes["query_id"].to_list()
        if samples:  # genes x samples
            gene_abundance = genome_genes.select(
                pl.col(samples).cast(pl.Float64)
            ).to_numpy()
        present_map = build_present_map(
            hits_by_genome.get((genome,), no_hits),
            "query_id",
            compiled.needed_features,
            gene_names,
        )
        # shortcut: rules that read rows filter the annotations once per genome; group them once if that gets slow.
        ev = Evaluator(
            gene_names,
            present_map,
            "query_id",
            annotations.filter(pl.col("genome") == genome),
            held_genes=lambda part, genome=genome: held_genes[part].get(
                (genome,), held_genes[part][None]
            ),
        )
        for rn, genome_counts in evaluated.items():
            with _in_rule(rn):
                present = ev.evaluate(rules[rn]).astype(bool)
            genome_counts.append(count := int(present.sum()))
            if samples and count:  # most rules hold for no gene of a genome
                sums[rn] += gene_abundance[present].sum(axis=0)
    counts.update(evaluated)

    dfs = {}
    for group, names in groups:
        if not names:
            continue
        # Structs, so genome and sample names can't collide with other columns.
        df = pl.DataFrame({label_col: names}).with_columns(
            pl.DataFrame(
                [counts[rn] for rn in names],
                schema={g: pl.Int64 for g in genomes},
                orient="row",
            ).to_struct("gene_count")
        )
        if samples:
            df = df.with_columns(
                pl.DataFrame(
                    [sums[rn] for rn in names], schema=samples, orient="row"
                ).to_struct("abundance")
            )
        dfs[group] = _with_rule_columns(
            df, compiled, group_col, label_col, additional_cols
        )
    return RuleResults(
        dfs,
        label_col,
        (label_col, group_col, *(additional_cols or [])),
        dict.fromkeys(dfs, "gene_count"),
        "abundance" if samples else None,
    )


def _evaluate_units(
    compiled: CompiledRules,
    samples: list[str],
    present_map: dict[str, np.ndarray],
    annotations: pl.DataFrame | pl.LazyFrame | None,
    group_col: str | None = "group",
    label_col: str | None = "name",
    sample_col: str | None = None,
    additional_cols: list[str] | None = None,
    anno_df: pl.DataFrame | None = None,
    value_col: str | None = None,
    hits: pl.DataFrame | None = None,
) -> RuleResults:
    """Presence or Coverage per genome or sample, with abundance from
    `anno_df[value_col]` when given."""
    ev = Evaluator(
        samples=samples,
        present_map=present_map,
        sample_col=sample_col,
        annotations=annotations,
        hits=hits,
    )
    dfs, value_cols = {}, {}
    rules = _available_rules(compiled, ev.columns)
    lists_genes = any(_returns_genes(n) for r in rules.values() for n in walk(r))
    listed = []  # the genes to list, per rule
    for group, names in _rules_by_group(compiled, group_col, label_col, rules):
        # One coverage mode per Group, checked when the sheet was compiled.
        coverage = any(coverage_mode(compiled.rule_options.get(rn, {})) for rn in names)
        check_col = "coverage_percentage" if coverage else "present"
        frames = []
        for rn in names:
            options = compiled.rule_options.get(rn, {})
            expr = rules[rn]
            mode = coverage_mode(options)
            with _in_rule(rn):
                if mode:
                    out = ev.coverage(expr, mode)
                else:
                    out = pl.DataFrame(
                        {
                            "present": ev.evaluate(expr).astype(bool),
                            sample_col: ev.samples,
                        }
                    )
            out = out.with_columns(pl.lit(rn).alias(label_col))
            # anno_df/present_map hold uppercased ids (CompiledRules.needed_features)
            features = sorted({f.upper() for f in compiled.features_by_rules[rn]})
            # Coverage: each part counted contributes where it is true.
            parts = coverage_parts(expr, mode) if mode else (expr,)
            ids = [set() for _ in samples]  # every Hit of these Gene IDs counts
            group_hits = []  # the Hits of the genes a part gave: key, hit
            for part in parts:
                held = ev.evaluate(part).astype(bool)
                for node, where in ev.contributions(part, held):
                    if isinstance(node, Name):
                        for i in np.flatnonzero(where):
                            ids[i].add(str(node).upper())
                        continue
                    genes = ev.held_genes(node).filter(
                        pl.col(sample_col).is_in(list(np.asarray(samples)[where]))
                    )
                    group_hits.append(genes.explode("_hits").drop_nulls("_hits"))
                    if _returns_genes(node):
                        listed.append(genes.with_columns(pl.lit(rn).alias(label_col)))
            key = list(dict.fromkeys([sample_col, "genome", "query_id"]))
            group_hits = (
                pl.concat(group_hits).rename({"_hits": "hit"}).select(*key, "hit")
                if group_hits
                else pl.DataFrame(
                    schema={**{k: pl.String for k in key}, "hit": pl.String}
                )
            )
            id_pairs = pl.DataFrame(
                [(sample, i) for sample, found in zip(samples, ids) for i in found],
                schema={sample_col: pl.String, "hit": pl.String},
                orient="row",
            )
            named = [set(found) for found in ids]
            for sample, hit in group_hits.select(sample_col, "hit").iter_rows():
                named[ev._sample_index[sample]].add(hit)

            # join on the sample column, so the order of `out` doesn't matter
            hit_df = pl.DataFrame(
                {
                    sample_col: samples,
                    "gene_ids_present": [", ".join(sorted(n)) for n in named],
                }
            )
            out = out.join(
                hit_df, on=sample_col, how="left", validate="1:1", maintain_order="left"
            )
            if anno_df is not None:
                # Each contributing Hit once, though a Gene ID and a group reach it.
                rule_hits = anno_df.filter(pl.col("hit").is_in(features))
                contributing = pl.concat(
                    [
                        rule_hits.join(id_pairs, on=[sample_col, "hit"], how="semi"),
                        rule_hits.join(group_hits, on=[*key, "hit"], how="semi"),
                    ]
                ).unique([*key, "hit"])
                out = out.join(
                    contributing.group_by(sample_col).agg(pl.col(value_col).sum()),
                    on=sample_col,
                    how="left",
                    validate="1:1",
                ).with_columns(pl.col(value_col).fill_null(0))
            frames.append(out)

        if frames:
            dfs[group] = _with_rule_columns(
                pl.concat(frames), compiled, group_col, label_col, additional_cols
            )
            value_cols[group] = check_col
    return RuleResults(
        dfs,
        label_col,
        (label_col, group_col, *(additional_cols or [])),
        value_cols,
        value_col,
        _listed_genes(listed, ev, label_col) if lists_genes else None,
    )


def _listed_genes(
    listed: list[pl.DataFrame], ev: Evaluator, label_col: str
) -> pl.DataFrame:
    """One row per rule and gene in `listed`, rules in that order: where the gene
    is, as far as the annotations say, and the Gene IDs it counted for."""
    gene = ev._gene_key
    place = [c for c in ("scaffold", "gene_number") if c in ev.columns]
    columns = [label_col, *gene[:-1], *place, "query_id", "gene_ids"]
    if not listed:
        return pl.DataFrame(schema=dict.fromkeys(columns, pl.String))
    genes = (
        pl.concat(listed)
        .group_by(label_col, *gene, maintain_order=True)
        .agg(gene_ids=pl.col("_hits").explode().drop_nulls().unique().sort())
        .with_columns(
            pl.col("gene_ids").list.join(", "),
            _rule=pl.col(label_col).rle_id(),
        )
    )
    places = ev.annotations.lazy().select(*gene, *place).unique(gene).collect()
    genes = genes.join(places, on=gene, how="left")
    if "gene_number" in place:
        genes = genes.with_columns(pl.col("gene_number").cast(pl.Int64, strict=False))
    return genes.sort("_rule", *gene[:-1], *place, "query_id").select(columns)
