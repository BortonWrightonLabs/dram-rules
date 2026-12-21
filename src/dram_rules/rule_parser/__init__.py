from __future__ import annotations

from dataclasses import dataclass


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
