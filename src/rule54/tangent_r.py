"""Exact two-variable, first-order RLL certificate on the rotation family.

The local equation is X_3 L_1 - L_5 X_1 = h_1 D - D h_5, with
D=L_5 L_3 L_1. A single normalized sparse pivot chart defines the base
samples. Tensor-product interpolation of (X,lambda) constructs a polynomial
solution to the homogeneous equation. Columns are verified over the integers.
"""

from collections import defaultdict
from .exact_jobs import exact_map
from functools import lru_cache, reduce
from math import lcm
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz, fmpz_mat, fmpz_poly
import sympy as sp
from .charges import certificate, density
from .conservation import pad
from .model import rotation
from .r_deformation import local_s, spectral_block
from .r_matrix import _coefficient_rows, _equation, _join
from .r_surface import extrapolate, integer_samples, scalar_polynomial, setup
from .rotation_lax import cleared_tensor, sparse_product

IDENTITY = {(i, i): 1 for i in range(64)}


def _certificate(family):
    if family == "rotation_family":
        return certificate("rotation_tangent_r")
    if family == "det_minus_core":
        return certificate("det_minus_tangent_r")
    raise ValueError("Unknown tangent family")


def _face(s, family):
    if family == "rotation_family":
        return rotation(s)
    if family == "det_minus_core":
        return (2, 3, s, (3 * sp.sympify(s) - 1) / 2)
    raise ValueError("Unknown tangent family")


@lru_cache(maxsize=1)
def _chart():
    data = certificate("rotation_tangent_r")
    ids = [divmod(j, 1024) for _, rows in data["blocks"] for j in rows]
    return data, ids


@lru_cache(maxsize=1)
def _fixed_deformation(s, family="rotation_family"):
    polys, _ = cleared_tensor("L", family)
    rows = {}
    for pos, polynomial in polys.items():
        coeff = defaultdict(int)
        for (i, j), value in polynomial.terms():
            coeff[int(j)] += value * s ** int(i)
        rows[pos] = fmpq_poly([coeff[i] for i in range(max(coeff) + 1)])
    scale = lcm(*(int(v.denominator) for f in rows.values() for v in f))
    return {k: fmpz_poly([int(c * scale) for c in f]) for k, f in rows.items()}


@lru_cache(maxsize=400)
def _slope(s, family="rotation_family"):
    entries = density(_face(s, family)).todok()
    rational = {pos: fmpq(int(v.p), int(v.q)) for pos, v in entries.items()}
    den = lcm(*(int(x.denominator) for x in rational.values()))
    integer = {pos: v.numerator * (den // v.denominator) for pos, v in rational.items()}
    return rational, integer, den


def _linear_system(lax, h, pivot_positions=None):
    """Use only the required entries of h_1 D - D h_5 in the pivot solve."""
    g, hright = _join(lax, IDENTITY), _join(IDENTITY, lax)
    gs, hs = _coefficient_rows(g, hright)
    _, _, support, _ = setup()
    ids = _chart()[1] if pivot_positions is None else pivot_positions
    matrix = {1024 * r + c: _equation(1024 * r + c, gs, hs, support) for r, c in ids}
    double = sparse_product(pad(lax, 6, 2, 0), pad(lax, 6, 0, 2))
    local_rows, h_rows, h_cols = (defaultdict(list) for _ in range(3))
    for (i, j), v in lax.items():
        local_rows[i].append((j, v))
    for (i, j), v in h.items():
        h_rows[i].append((j, v))
        h_cols[j].append((i, v))

    @lru_cache(maxsize=None)
    def triple(r, c):
        high, low = divmod(r, 64)
        first, last = divmod(c, 4)
        return sum(
            v * double.get(((64 * high + k) // 4, first), 0)
            for k, v in local_rows[low]
            if k % 4 == last
        )

    rhs = {}
    for r, c in ids:
        head, tail = divmod(r, 16)
        first, last = divmod(c, 64)
        rhs[1024 * r + c] = sum(
            v * triple(16 * j + tail, c) for j, v in h_rows[head]
        ) - sum(triple(r, 64 * first + j) * v for j, v in h_cols[last])
    return matrix, rhs


def cramer(s, w, family="rotation_family"):
    """Axis derivative at the node, normalized by L[63,63]=1 and X[51,51]=0."""
    local = {k: f(w) for k, f in _fixed_deformation(s, family).items()}
    last = local[63, 63]
    lax = {k: fmpq(v, last) for k, v in local.items() if v}
    matrix, rhs = _linear_system(lax, _slope(s, family)[0])
    chart, _ = _chart()
    sol = {chart["anchor"]: fmpq(0)}
    for cols, ids in chart["blocks"]:
        current = set(cols)
        rows = [matrix[i] for i in ids]
        rest = [
            rhs[i] - sum(v * sol[k] for k, v in row.items() if v and k not in current)
            for i, row in zip(ids, rows)
        ]
        if len(cols) == 1:
            j = cols[0]
            sol[j] = fmpq(rest[0]) / rows[0][j]
        else:
            m = fmpq_mat([[row.get(k, 0) for k in cols] for row in rows])
            values = m.solve(fmpq_mat([[v] for v in rest]))
            sol.update({k: values[i, 0] for i, k in enumerate(cols)})
    return [sol[k] for k in setup()[3]]


def verify_node(lax, h, hden, coordinates, lam):
    """All 1024 squared local entries; inputs are arbitrary integer scalings."""
    g, other = _join(lax, IDENTITY), _join(IDENTITY, lax)
    double = sparse_product(pad(lax, 6, 2, 0), pad(lax, 6, 0, 2))
    triple = sparse_product(pad(double, 8, 2, 0), g)
    first = sparse_product(pad(h, 6, 0, 4), triple)
    last = sparse_product(triple, pad(h, 6, 4, 0))
    x = {divmod(k, 256): v for k, v in zip(setup()[3], coordinates) if v}
    left = sparse_product(pad(x, 8, 2, 0), g)
    right = sparse_product(other, pad(x, 8, 0, 2))
    scale = hden * lax[63, 63] ** 2
    return all(
        scale * (left.get(key, 0) - right.get(key, 0))
        == lam * (first.get(key, 0) - last.get(key, 0))
        for key in first.keys() | last.keys() | left.keys() | right.keys()
    )


def _dimensions(family="rotation_family"):
    d = _certificate(family)
    return tuple(
        d[k] + 1
        for k in ("degree_s", "degree_w", "residual_degree_s", "residual_degree_w")
    )


def _write_line(args):
    s, directory, family = args
    d = _certificate(family)
    _, nw, _, target_w = _dimensions(family)
    w0 = d["first_w"]
    den = scalar_polynomial(d["w_anchors"][s - d["first_s"]])
    ratio = scalar_polynomial(d["s_anchor"])(s) / den(w0)
    base = []
    for w in range(w0, w0 + nw):
        scale = ratio * den(w)
        base.append([v * scale for v in cramer(s, w, family)] + [scale])
    common, base = integer_samples(base)
    ext = extrapolate(base, target_w - nw)
    for j in range(target_w):
        matrix, k = (base, j) if j < nw else (ext, j - nw)
        row = [matrix[k, i] for i in range(matrix.ncols())]
        g = reduce(fmpz.gcd, row, fmpz(0))
        ratio = fmpq(g, common)
        path = Path(directory) / f"{s}_{j}"
        with path.open("wb") as stream:
            pickle.dump(
                (
                    int(ratio.numerator),
                    int(ratio.denominator),
                    [int(v // g) for v in row],
                ),
                stream,
                protocol=5,
            )


def _read_column(args):
    j, directory, library, family = args
    data = _certificate(family)
    ns, _, _, _ = _dimensions(family)
    s0 = data["first_s"]
    rows = []
    for s in range(s0, s0 + ns):
        path = Path(directory) / f"{s}_{j}"
        with path.open("rb") as f:
            rows.append(pickle.load(f))
    return check_column_values(data["first_w"] + j, rows, library, family)


def check_column_values(w, rows, library=None, family="rotation_family"):
    from .tangent_native import verify_node as native_verify

    data = _certificate(family)
    ns, _, target_s, _ = _dimensions(family)
    s0 = data["first_s"]
    common = lcm(*(d for _, d, _ in rows))
    base = fmpz_mat(
        [[fmpz(v) * (a * (common // d)) for v in row] for a, d, row in rows]
    )
    rows.clear()
    pol = spectral_block(fmpq(w), family)
    i = 0
    while i < target_s:
        if i == 0:
            piece = base
        else:
            piece = extrapolate(base, min(16, target_s - i), offset=i - ns)
        for k in range(piece.nrows()):
            row = [piece[k, jj] for jj in range(piece.ncols())]
            g = reduce(fmpz.gcd, row, fmpz(0))
            if not g:
                return False
            row = [v // g for v in row]
            _, h, hd = _slope(s0 + i + k, family)
            args = local_s(pol, s0 + i + k), h, hd, row[:-1], row[-1]
            ok = native_verify(library, *args) if library else verify_node(*args)
            if not ok:
                return False
        i += piece.nrows()
    return True


def check_degree_bounds(family="rotation_family"):
    data = _certificate(family)
    table, _ = cleared_tensor("L", family)
    ds, dw = (max(int(v.degrees()[i]) for v in table.values()) for i in range(2))
    s = sp.Symbol("s")
    entries = {sp.cancel(x) for x in density(_face(s, family)).values()}
    pol = [tuple(sp.Poly(y, s) for y in x.as_numer_denom()) for x in entries]
    common = reduce(sp.lcm, (b for _, b in pol), sp.Poly(1, s))
    dh = max([common.degree()] + [(a * common.exquo(b)).degree() for a, b in pol])
    return (data["degree_s"] + 3 * ds + dh, data["degree_w"] + 3 * dw) == (
        data["residual_degree_s"],
        data["residual_degree_w"],
    )


def verify(workers=5, temporary_parent=None, *, family="rotation_family"):
    """Reconstruct and check each node of the exact bivariate root-bound proof."""
    if not check_degree_bounds(family):
        raise ValueError("The independent residual degree bound is incorrect")
    data = _certificate(family)
    ns, _, ts, tw = _dimensions(family)
    if not scalar_polynomial(data["s_anchor"])(data["first_s"]):
        raise ValueError("The homogeneous solution has a zero anchor here")
    with TemporaryDirectory(
        prefix="rule54-tangent-", dir=temporary_parent
    ) as directory:
        from .tangent_native import compile_checker

        library = compile_checker(directory)
        exact_map(
            _write_line,
            (
                (s, directory, family)
                for s in range(data["first_s"], data["first_s"] + ns)
            ),
            workers,
        )
        ok = exact_map(
            _read_column, ((j, directory, library, family) for j in range(tw)), workers
        )
    return all(ok), ts * tw
