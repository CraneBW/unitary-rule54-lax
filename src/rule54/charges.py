"""Six-site densities, including the lower-range terms for the next two charges."""

import gzip
import json
from functools import lru_cache
from pathlib import Path
import sysconfig
import sympy as sp
from .model import PARAMETERS, embed

CERTIFICATES = Path(__file__).resolve().parents[2] / "certificates"
if not (CERTIFICATES / "q3.json").is_file():
    CERTIFICATES = (
        Path(sysconfig.get_path("data")) / "share" / "rule54-exact" / "certificates"
    )


@lru_cache(maxsize=None)
def certificate(name):
    path = CERTIFICATES / (name + ".json")
    if path.is_file():
        return json.loads(path.read_text())
    with gzip.open(path.with_suffix(".json.gz"), "rt") as stream:
        return json.load(stream)


@lru_cache(maxsize=None)
def _formulas(name):
    namespace = {str(var): var for var in PARAMETERS}
    return tuple(
        sp.sympify(expr, locals=namespace) for expr in certificate(name)["formulas"]
    )


def density(params=PARAMETERS, name="q3"):
    if name not in ("q3", "htilde", "hhtilde"):
        raise ValueError("Unknown density")
    subs = dict(zip(PARAMETERS, map(sp.sympify, params), strict=True))
    values = [v.xreplace(subs) for v in _formulas(name)]
    if any(v.has(sp.nan, sp.zoo) for v in values):
        raise ValueError("This normalization has a pole at these parameters")
    return sp.SparseMatrix(
        64, 64, {(r, c): values[k] for r, c, k in certificate(name)["entries"]}
    )


def _translations(n, matrix):
    if n < 6 or n % 2:
        raise ValueError("Expected an even ring with at least six spins")
    return [embed(matrix, n, i) for i in range(0, n, 2)]


def charge6(n, params):
    return sum(_translations(n, density(params)), sp.SparseMatrix.zeros(1 << n))


def commutator(x, y):
    return x * y - y * x


def charge10(n, params):
    if n < 10:
        raise ValueError("The unwrapped range-ten density requires at least ten spins")
    h = _translations(n, density(params))
    t = _translations(n, density(params, "htilde"))
    m = len(h)
    return sum(
        (t[i] - commutator(h[i], h[(i + 1) % m] + h[(i + 2) % m]) for i in range(m)),
        sp.SparseMatrix.zeros(1 << n),
    )


def apply_charge14(n, params, vector):
    """Apply the explicit range-fourteen charge to a sparse column without building Q14."""
    if n < 14 or n % 2 or vector.shape != (1 << n, 1):
        raise ValueError("Expected a column on an even ring of at least fourteen spins")
    # Store each density by input column; only basis states in the vector are visited.
    from collections import defaultdict

    matrices = {}
    for name in ("q3", "htilde", "hhtilde"):
        columns = defaultdict(list)
        for (row, col), value in density(params, name).todok().items():
            columns[col].append((row, value))
        matrices[name] = columns
    mask = (1 << n) - 1

    def apply(name, cell, v):
        start = 2 * (cell % (n // 2))
        low = n - 6
        out = defaultdict(int)
        for word, amp in v.items():
            rotated = ((word << start) | (word >> (n - start))) & mask
            old = rotated >> low
            outside = rotated & ((1 << low) - 1)
            for new, weight in matrices[name][old]:
                updated = (new << low) | outside
                dest = ((updated >> start) | (updated << (n - start))) & mask
                out[dest] += weight * amp
        return {word: amp for word, amp in out.items() if amp}

    def add(*terms):
        out = defaultdict(int)
        for scalar, v in terms:
            for key, amp in v.items():
                out[key] += scalar * amp
        return {word: amp for word, amp in out.items() if amp}

    def bracket(f, g, v):
        return add((1, f(g(v))), (-1, g(f(v))))

    source = {i: amp for (i, _), amp in vector.todok().items()}
    total = {}
    half = sp.Rational(1, 2)
    for i in range(n // 2):

        def singles(offset, v, name="q3"):
            return apply(name, i + offset, v)

        def inner(v):
            return bracket(
                lambda x: add((1, singles(0, x)), (1, singles(1, x))),
                lambda x: singles(2, x),
                v,
            )

        def outer(v):
            return add((1, singles(4, v)), (1, singles(3, v)), (half, singles(2, v)))

        second = bracket(
            lambda x: singles(4, x),
            lambda x: add((1, singles(2, x, "htilde")), (1, singles(3, x, "htilde"))),
            source,
        )
        third = bracket(
            lambda x: add((1, singles(2, x)), (1, singles(3, x))),
            lambda x: singles(4, x, "htilde"),
            source,
        )
        total = add(
            (1, total),
            (1, bracket(outer, inner, source)),
            (-1, second),
            (half, third),
            (1, singles(0, source, "hhtilde")),
        )
    return sp.SparseMatrix(1 << n, 1, {(i, 0): v for i, v in total.items()})


def polynomial_density(params=PARAMETERS):
    """Primitive polynomial normalization (det F)^3 h/16, including det F=0."""
    a, b, c, d = PARAMETERS
    mapping = dict(zip(PARAMETERS, map(sp.sympify, params), strict=True))
    values = [
        sp.cancel((a * d - b * c) ** 3 * v / 16).xreplace(mapping)
        for v in _formulas("q3")
    ]
    return sp.SparseMatrix(
        64, 64, {(i, j): values[k] for i, j, k in certificate("q3")["entries"]}
    )


def source_lax_jet(params):
    """The published density normalization through cubic order, as exact matrices."""
    h = density(params)
    t = density(params, "htilde")
    tt = density(params, "hhtilde")
    return [
        sp.SparseMatrix.eye(64),
        h,
        (h * h + t) / 2,
        (h * h * h + h * t + 2 * t * h - 2 * tt) / 6,
    ]


def highest_range_witness(local_density=None, eigenvalue=None):
    """Common contraction eigenvalue for the maximum-range nested commutators."""
    from collections import defaultdict

    local_density = density() if local_density is None else local_density
    if eigenvalue is None:
        eigenvalue = -64 * PARAMETERS[0] ** 4
    eta = embed(local_density, 8, 0) + embed(local_density, 8, 2)
    blocks = defaultdict(dict)
    for (i, j), value in eta.todok().items():
        left_out, right_out = divmod(i, 16)
        left_in, right_in = divmod(j, 16)
        blocks[left_out, left_in][right_out, right_in] = value
    first = blocks[1, 6]
    step = defaultdict(int)
    for (i, j), value in first.items():
        if i == 9:
            for pair, h in blocks[j, 6].items():
                step[pair] += value * h
        if j == 6:
            for pair, h in blocks[9, i].items():
                step[pair] -= value * h
    return (
        bool(first)
        and sp.cancel(first.get((8, 0), 0) - eigenvalue) == 0
        and all(
            sp.cancel(step[k] - eigenvalue * first.get(k, 0)) == 0
            for k in set(step) | set(first)
        )
    )
