"""Safe array expressions over named fields (no Qt)."""

from __future__ import annotations

import ast
import operator

import numpy as np

_BIN = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}
_FUNCS = {
    "sqrt": np.sqrt,
    "abs": np.abs,
    "exp": np.exp,
    "log": np.log,
    "sin": np.sin,
    "cos": np.cos,
    "maximum": np.maximum,
    "minimum": np.minimum,
}


def _parse(expr):
    try:
        return ast.parse(str(expr).strip(), mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"cannot parse {expr!r}: {exc.msg}")


def reads(expr):
    """Field names an expression uses."""
    return sorted(
        {
            n.id
            for n in ast.walk(_parse(expr))
            if isinstance(n, ast.Name) and n.id not in _FUNCS
        }
    )


def evaluate(expr, fields):
    """Evaluate ``expr`` with ``fields`` (name -> array); only arithmetic and
    the functions in ``_FUNCS`` are allowed."""

    def go(n):
        if isinstance(n, ast.Expression):
            return go(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, ast.Name):
            if n.id not in fields:
                raise KeyError(f"unknown field {n.id!r}")
            return np.asarray(fields[n.id], float)
        if isinstance(n, ast.BinOp) and type(n.op) in _BIN:
            return _BIN[type(n.op)](go(n.left), go(n.right))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            return -go(n.operand) if isinstance(n.op, ast.USub) else go(n.operand)
        if (
            isinstance(n, ast.Call)
            and isinstance(n.func, ast.Name)
            and n.func.id in _FUNCS
            and not n.keywords
        ):
            return _FUNCS[n.func.id](*[go(a) for a in n.args])
        raise ValueError("unsupported expression")

    with np.errstate(all="ignore"):
        return go(_parse(expr))
