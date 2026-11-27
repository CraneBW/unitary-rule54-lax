"""Exact Taylor lifting of the half-step intertwining equation.

Each sparse matrix has one common polynomial denominator in a,b,c,d.
"""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
import sympy as sp
from flint import fmpq, fmpq_mpoly_ctx
from .model import PARAMETERS
from .charges import certificate, _formulas
from .conservation import pad

RING = fmpq_mpoly_ctx.get(tuple("abcd"))
ONE = RING.constant(1)
ZERO = RING.constant(0)


@dataclass
class Matrix:
    entries: dict
    denominator: object
    width: int

    def on(self, left, right):
        return Matrix(
            pad(self.entries, self.width, left, right),
            self.denominator,
            self.width + left + right,
        )

    def scaled(self, scalar):
        return Matrix(
            {ij: v * scalar for ij, v in self.entries.items()},
            self.denominator,
            self.width,
        )

    def __matmul__(self, other):
        if self.width != other.width:
            raise ValueError("Different local supports")
        cols = defaultdict(list)
        for (i, j), v in other.entries.items():
            cols[i].append((j, v))
        out = {}
        for (i, k), v in self.entries.items():
            for j, w in cols[k]:
                out[i, j] = out.get((i, j), ZERO) + v * w
        return Matrix(
            {ij: v for ij, v in out.items() if v},
            self.denominator * other.denominator,
            self.width,
        )

    def __add__(self, other):
        if self.width != other.width:
            raise ValueError("Different local supports")
        g = self.denominator.gcd(other.denominator)
        a = other.denominator // g
        b = self.denominator // g
        out = {k: v * a for k, v in self.entries.items()}
        for k, v in other.entries.items():
            out[k] = out.get(k, ZERO) + b * v
        return Matrix(
            {k: v for k, v in out.items() if v}, self.denominator * a, self.width
        )

    def reduced(self):
        div = self.denominator
        for v in self.entries.values():
            div = div.gcd(v)
            if div == ONE:
                return self
        return Matrix(
            {k: v // div for k, v in self.entries.items()},
            self.denominator // div,
            self.width,
        )

    def trace_left_pair(self):
        width = self.width - 2
        size = 1 << width
        out = {}
        for (i, j), v in self.entries.items():
            if i // size == j // size:
                key = i % size, j % size
                out[key] = out.get(key, ZERO) + v
        return Matrix(
            {k: v / 4 for k, v in out.items() if v}, self.denominator, width
        ).reduced()


def _poly(expr):
    pol = sp.Poly(expr, *PARAMETERS, domain=sp.QQ)
    return RING.from_dict({m: fmpq(int(q.p), int(q.q)) for m, q in pol.terms()})


@lru_cache(maxsize=3)
def field_density(name):
    vals = [tuple(_poly(t) for t in sp.fraction(sp.cancel(v))) for v in _formulas(name)]
    den = ONE
    for _, b in vals:
        den = den * (b // den.gcd(b))
    nums = [a * (den // b) for a, b in vals]
    return Matrix({(i, j): nums[k] for i, j, k in certificate(name)["entries"]}, den, 6)


def face_pair():
    a, b, c, d = RING.gens()
    delta = a * d - b * c
    off = {(i ^ 2, i): ONE for i in (1, 3, 4, 5, 6, 7)}
    forward = Matrix(off | {(0, 0): a, (0, 2): b, (2, 0): c, (2, 2): d}, ONE, 3)
    inverse = Matrix(
        {k: delta for k in off} | {(0, 0): d, (0, 2): -b, (2, 0): -c, (2, 2): a},
        delta,
        3,
    )
    return forward, inverse


@lru_cache(maxsize=3)
def lax_taylor(order):
    h = field_density("q3")
    if order == 1:
        return h
    t = field_density("htilde")
    if order == 2:
        return ((h @ h) + t).scaled(fmpq(1, 2)).reduced()
    if order == 3:
        tt = field_density("hhtilde")
        return (
            ((h @ h @ h) + (h @ t) + (t @ h).scaled(2) + tt.scaled(-2))
            .scaled(fmpq(1, 6))
            .reduced()
        )
    raise ValueError("The explicit jet covers orders 1 through 3")


def half_step_jet(order):
    if order not in (1, 2, 3):
        raise ValueError("The explicit jet covers orders 1 through 3")
    u, inv = face_pair()
    b = [inv.on(0, 2) @ inv.on(2, 0)]
    u1, u3, u5 = (u.on(k, 4 - k) for k in (0, 2, 4))

    def transport(k):
        return (u @ k.trace_left_pair() @ inv).on(0, 2).reduced()

    for n in range(1, order + 1):
        source = Matrix({}, ONE, 7)
        for j in range(1, n + 1):
            lax = lax_taylor(j)
            forward = u1 @ lax.on(1, 0) @ b[n - j].on(0, 2)
            reverse = b[n - j].on(2, 0) @ lax.on(0, 1) @ u5
            source = source + forward + reverse.scaled(-1)
        source = source.reduced()
        y = (u3 @ source).trace_left_pair()
        t = transport(y)
        k = y + t + transport(t)
        bn = (inv.on(0, 2) @ k @ inv.on(2, 0)).reduced()
        residual = (
            (bn.on(2, 0) @ u5) + (u1 @ bn.on(0, 2)).scaled(-1) + source.scaled(-1)
        )
        if residual.entries:
            raise ArithmeticError(
                f"Order {n} has {len(residual.entries)} nonzero entries"
            )
        b.append(bn)
    return b
