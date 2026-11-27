"""Endpoint determinant balance and exact synthesis into three-spin IRF gates."""

from collections import Counter, defaultdict
from dataclasses import dataclass

import sympy as sp

from .charges import certificate


class _Components:
    def __init__(self, size):
        self.parent = list(range(size))

    def root(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def join(self, i, j):
        a, b = sorted((self.root(i), self.root(j)))
        self.parent[b] = a


def verify_endpoint_balance():
    """Check an integer combination of restricted half-step determinant identities."""
    formula = certificate("irf_factorization")
    multipliers = dict(formula["sectors"])
    table = certificate("rotation_family")
    supports = {key: [(i, j) for i, j, *_ in table[key]] for key in ("L", "B")}
    supports["U"] = [(0, 0), (0, 2), (2, 0), (2, 2)] + [
        (i ^ 2, i) for i in (1, 3, 4, 5, 6, 7)
    ]
    widths = {"U": 3, "B": 5, "L": 6}
    local = {}
    for key, edges in supports.items():
        size = 1 << widths[key]
        graph = _Components(2 * size)
        for i, j in edges:
            graph.join(i, size + j)
        outputs = defaultdict(list)
        for i in range(size):
            outputs[graph.root(i)].append(i)
        if any(
            len(nodes) != sum(graph.root(size + j) == k for j in range(size))
            for k, nodes in outputs.items()
        ):
            return False
        local[key] = list(outputs.values())
    if {key: len(value) for key, value in local.items()} != formula["factor_blocks"]:
        return False
    graph = _Components(6 * 128)
    paths = (
        (0, 1, "U", 4, 1),
        (1, 2, "L", 0, 1),
        (2, 5, "B", 2, 1),
        (0, 3, "B", 0, -1),
        (3, 4, "L", 1, -1),
        (4, 5, "U", 0, -1),
    )
    occurrences = []
    for before, after, key, site, sign in paths:
        right = 7 - site - widths[key]
        for left in range(1 << site):
            for tail in range(1 << right):
                outer = (left << (7 - site)) | tail
                for i, j in supports[key]:
                    graph.join(
                        128 * before + outer + (j << right),
                        128 * after + outer + (i << right),
                    )
                for k, nodes in enumerate(local[key]):
                    occurrences.append(
                        (128 * after + outer + (nodes[0] << right), key, k, sign)
                    )
    if {graph.root(i) for i in range(6 * 128)} != set(multipliers):
        return False
    total = Counter()
    for pos, key, k, sign in occurrences:
        total[key, k] += sign * multipliers[graph.root(pos)]
    return all(
        total[key, k] == ((-1) ** (nodes[0] // 32 + nodes[0] % 2) if key == "L" else 0)
        for key, groups in local.items()
        for k, nodes in enumerate(groups)
    )


@dataclass(frozen=True)
class Operation:
    """A two-level shear, interchange, or one-coordinate rescaling on four data bits."""

    kind: str
    i: int
    j: int
    weight: object = 1

    def inverse(self):
        if self.kind == "scale":
            return Operation(self.kind, self.i, self.j, sp.S.One / self.weight)
        if self.kind == "shear":
            return Operation(self.kind, self.i, self.j, -self.weight)
        return self


def _eliminate(matrix):
    """Chronological off-diagonal operations and diagonal entries realizing a block."""
    a = matrix.as_mutable()
    restore = []
    for j in range(16):
        if not a[j, j]:
            pivot = next((i for i in range(j + 1, 16) if a[i, j]), None)
            if pivot is None:
                raise ValueError("The selected Lax block is singular")
            a[j, :] = a[j, :] + a[pivot, :]
            restore.append(Operation("shear", j, pivot, -sp.S.One))
        for i in range(16):
            if i != j and a[i, j]:
                v = sp.cancel(a[i, j] / a[j, j])
                a[i, :] = (a[i, :] - v * a[j, :]).applyfunc(sp.cancel)
                restore.append(Operation("shear", i, j, v))
    return [a[i, i] for i in range(16)], reversed(restore)


def _single_block(matrix, end, value):
    diagonal, shears = _eliminate(matrix)
    for i, t in enumerate(diagonal):
        if t != 1:
            yield end, value, Operation("scale", i, i, t)
    for op in shears:
        yield end, value, op


def _conditional_commutator(a, b):
    # In chronological order B^-1, A^-1, B, A. The endpoints stay passive.
    yield 5, 1, b.inverse()
    yield 0, 1, a.inverse()
    yield 5, 1, b
    yield 0, 1, a


def endpoint_operations(lax):
    """Factor a balanced checked tensor into elementary operations with a single endpoint control.

    Each output is (control site, required bit, Operation), in chronological order.
    The data sites are numbered 1 through 4. Endpoints are sites 0 and 5.
    """
    if lax.shape != (64, 64) or any((i ^ j) & 33 for i, j in lax.todok()):
        raise ValueError("A six-spin tensor diagonal on both endpoints is required")
    blocks = []
    for left, right in ((0, 0), (0, 1), (1, 0), (1, 1)):
        ix = [32 * left + 2 * i + right for i in range(16)]
        blocks.append(lax.extract(ix, ix))
    a0, m01, a1, m11 = blocks
    b1 = a0.inv() * m01
    center = a1.inv() * m11 * b1.inv()
    diagonal, shears = _eliminate(center)
    if sp.cancel(sp.prod(diagonal) - 1) != 0:
        raise ValueError("Conditional block determinants are unbalanced")
    yield from _single_block(b1, 5, 1)
    for i, t in enumerate(diagonal[:-1]):
        if t != 1:
            yield from _conditional_commutator(
                Operation("scale", i, i, t), Operation("swap", i, 15)
            )
    for op in shears:
        k = next(k for k in range(16) if k not in (op.i, op.j))
        yield from _conditional_commutator(
            Operation("shear", op.i, k, op.weight),
            Operation("shear", k, op.j, sp.S.One),
        )
    yield from _single_block(a0, 0, 0)
    yield from _single_block(a1, 0, 1)


def _power(kind, weight, exponent):
    if kind == "X":
        phase = sp.S.NegativeOne**exponent
        return sp.Matrix([[1 + phase, 1 - phase], [1 - phase, 1 + phase]]) / 2
    if kind == "shear":
        return sp.Matrix([[1, 0], [weight * exponent, 1]])
    scale = sp.sympify(weight) ** exponent
    return sp.diag(scale, 1) if kind == "scale0" else sp.diag(1, scale)


def _neighbor(control, value, target, matrix):
    entries = {}
    for word in range(8):
        left, bit, right = word // 4, (word // 2) % 2, word % 2
        if control is None or (left if control < target else right) == value:
            for out in range(2):
                entries[4 * left + 2 * out + right, word] = matrix[out, bit]
        else:
            entries[word, word] = 1
    return target - 1, sp.SparseMatrix(8, 8, entries)


_X = sp.Matrix([[0, 1], [1, 0]])


def _swap_sites(i, j):
    return (_neighbor(i, 1, j, _X), _neighbor(j, 1, i, _X), _neighbor(i, 1, j, _X))


def _one_control(control, value, target, matrix):
    swaps = []
    if control is not None:
        step = 1 if control > target else -1
        while abs(control - target) > 1:
            swaps.extend(_swap_sites(target, target + step))
            target += step
    yield from swaps
    yield _neighbor(control, value, target, matrix)
    yield from reversed(swaps)


def _controlled(controls, target, kind, weight, exponent):
    if len(controls) < 2:
        control, value = controls[0] if controls else (None, 0)
        yield from _one_control(control, value, target, _power(kind, weight, exponent))
        return
    chosen = next(c for c in controls if 1 <= c[0] <= 4)
    others = tuple(c for c in controls if c != chosen)
    half = exponent / 2
    yield from _controlled((chosen,), target, kind, weight, half)
    yield from _controlled(others, chosen[0], "X", 1, sp.S.One)
    yield from _controlled((chosen,), target, kind, weight, -half)
    yield from _controlled(others, chosen[0], "X", 1, sp.S.One)
    yield from _controlled(others, target, kind, weight, half)


def compile_operation(endpoint, value, op):
    """Yield chronological (start, 8-by-8 IRF) gates for one endpoint operation."""

    def bit(word, site):
        return (word >> (4 - site)) & 1

    if op.kind == "scale":
        target = 4
        controls = tuple((s, bit(op.i, s)) for s in (1, 2, 3)) + ((endpoint, value),)
        kind = "scale1" if bit(op.i, target) else "scale0"
        yield from _controlled(controls, target, kind, op.weight, sp.S.One)
        return
    target = next(s for s in range(1, 5) if bit(op.i ^ op.j, s))
    prepare = []
    for s in range(1, 5):
        if bit(op.j, s):
            prepare.append(_neighbor(None, 0, s, _X))
    for s in range(1, 5):
        if s != target and bit(op.i ^ op.j, s):
            prepare.extend(_one_control(target, 1, s, _X))
    controls = tuple((s, 0) for s in range(1, 5) if s != target) + ((endpoint, value),)
    yield from prepare
    yield from _controlled(
        controls, target, "X" if op.kind == "swap" else "shear", op.weight, sp.S.One
    )
    yield from reversed(prepare)


def short_face_gates(lax):
    """Yield an exact three-spin factorization; dyadic algebraic roots enter rescalings."""
    for endpoint, value, op in endpoint_operations(lax):
        yield from compile_operation(endpoint, value, op)
