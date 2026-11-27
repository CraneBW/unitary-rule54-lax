"""Bivariate Sutherland certificate over Q(q,u)[y]/(y²-G(q,u))."""

from functools import lru_cache, reduce
from math import lcm
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory

from flint import fmpq, fmpz, fmpz_mat, fmpz_poly
import sympy as sp

from .charges import certificate, density
from .elliptic_tangent import _quadratic, _small_solve
from .exact_jobs import exact_map
from .phase_elliptic import PHASE, _data, _face, _local_polynomials
from .r_surface import extrapolate, scalar_polynomial, setup
from .tangent_r import _linear_system, verify_node
from .tangent_native import compile_checker, verify_quadratic


@lru_cache(maxsize=1)
def _chart(family=PHASE):
    if family != PHASE:
        raise ValueError(
            "This grid certifies the balanced phase. For the stochastic line use the stochastic witness in primitive_period.json."
        )
    data = certificate("phase_tangent_r")
    if "pivot_source" in data:
        parent = certificate(data["pivot_source"])
        data = {**data, "anchor": parent["anchor"], "blocks": parent["blocks"]}
    return data, [divmod(i, 1024) for _, rows in data["blocks"] for i in rows]


@lru_cache(maxsize=1)
def _local(q, family=PHASE):
    data, weights, curve = _local_polynomials(q, family)
    local = {(i, j): (weights[a], weights[b]) for i, j, a, b in data["L"]}
    return local, curve


@lru_cache(maxsize=1)
def _slope(q, family=PHASE):
    h = {
        key: fmpq(int(h.p), int(h.q))
        for key, h in density(_face(q, family)).todok().items()
    }
    hd = lcm(*(int(v.denominator) for v in h.values()))
    return h, {k: v.numerator * (hd // v.denominator) for k, v in h.items()}, hd


def _coordinates(q, u, family=PHASE):
    local, curve = _local(q, family)
    field = _quadratic(curve(u), fmpq)
    weights = {ij: field(a(u), b(u)) for ij, (a, b) in local.items()}
    normalize = weights[63, 63].inverse()
    weights = {ij: v * normalize for ij, v in weights.items() if v}
    chart, positions = _chart(family)
    rows, source = _linear_system(weights, _slope(q, family)[0], positions)
    sol = {chart["anchor"]: field(0)}
    for cols, indices in chart["blocks"]:
        selected = set(cols)
        equations = [rows[i] for i in indices]
        rhs = [
            source[i] - sum(v * sol[j] for j, v in row.items() if j not in selected)
            for i, row in zip(indices, equations)
        ]
        if len(cols) == 1:
            j = cols[0]
            sol[j] = rhs[0] / equations[0][j]
        else:
            matrix = [[r.get(j, field(0)) for j in cols] for r in equations]
            sol.update(_small_solve(matrix, rhs, cols))
    return [sol[j] for j in setup()[3]]


def _primitive(row):
    divisor = reduce(fmpz.gcd, row, fmpz(0))
    if not divisor:
        raise ArithmeticError("Zero homogeneous interpolation vector")
    return divisor, [int(v // divisor) for v in row]


def _store(path, common, row):
    divisor, values = _primitive(row)
    ratio = fmpq(divisor, common)
    with path.open("wb") as stream:
        pickle.dump(
            (int(ratio.numerator), int(ratio.denominator), values), stream, protocol=5
        )


def _read(path):
    with path.open("rb") as stream:
        return pickle.load(stream)


def _base_line(task, provided=None):
    q, folder, family = task if len(task) == 3 else (*task, PHASE)
    d, _ = _chart(family)
    start = d["first_u"]
    den = scalar_polynomial(d["den_u"][q - d["first_q"]])
    ratio = scalar_polynomial(d["den_q"])(q) / den(start)
    for k in range(d["degree_u"] + 1):
        u = start + k
        scale = ratio * den(u)
        if provided is None:
            column = [c for v in _coordinates(q, u, family) for c in (v.a, v.b)]
        else:
            column = [
                fmpq(a, b) for pair in provided[k] for a, b in (pair[:2], pair[2:])
            ]
        row = [c * scale for c in column] + [scale]
        common = lcm(*(int(v.denominator) for v in row))
        _store(
            Path(folder) / f"base-{q}-{k}",
            common,
            [v.numerator * (common // v.denominator) for v in row],
        )


def _matrix(rows):
    common = lcm(*(d for _, d, _ in rows))
    return common, fmpz_mat(
        [[fmpz(v) * (a * (common // d)) for v in row] for a, d, row in rows]
    )


def _extend(variable, base_count, count):
    yield 0, variable
    for i in range(base_count, count, 8):
        yield i, extrapolate(variable, min(8, count - i), offset=i - base_count)


def _extend_q(task):
    k, folder, family = task if len(task) == 3 else (*task, PHASE)
    d, _ = _chart(family)
    directory = Path(folder)
    q0 = d["first_q"]
    base = d["degree_q"] + 1
    common, mat = _matrix(
        [_read(directory / f"base-{q0 + i}-{k}") for i in range(base)]
    )
    for i, part in _extend(mat, base, d["residual_degree_q"] + 1):
        if i == 0:
            continue
        for r in range(part.nrows()):
            _store(
                directory / f"base-{q0 + i + r}-{k}",
                common,
                [part[r, j] for j in range(part.ncols())],
            )


def _integer_lax(q, family=PHASE):
    weights, curve = _local(q, family)
    common = lcm(
        *(int(v.denominator) for pair in weights.values() for f in pair for v in f)
    )
    return {
        k: tuple(fmpz_poly([int(v * common) for v in f]) for f in row)
        for k, row in weights.items()
    }, curve


def _prepare(q, u, polynomials, curve, row, family=PHASE):
    value = curve(u)
    den, num = value.denominator, value.numerator
    # Y=den*y and Y²=den*num. A common scaling of L cancels from the equation.
    local = {ij: (den * a(u), b(u)) for ij, (a, b) in polynomials.items()}
    g = reduce(fmpz.gcd, (v for pair in local.values() for v in pair), fmpz(0))
    local = {k: (a // g, b // g) for k, (a, b) in local.items() if a or b}
    _, row = _primitive(row)
    coordinates = [(den * row[j], row[j + 1]) for j in range(0, len(row) - 1, 2)]
    _, h, hd = _slope(q, family)
    return local, h, hd, coordinates, den * row[-1], den * num


def _check_q(task):
    q, folder, library, family = task if len(task) == 4 else (*task, PHASE)
    d, _ = _chart(family)
    nu = d["degree_u"] + 1
    _, mat = _matrix([_read(Path(folder) / f"base-{q}-{k}") for k in range(nu)])
    polys, curve = _integer_lax(q, family)
    for i, part in _extend(mat, nu, d["residual_degree_u"] + 1):
        for r in range(part.nrows()):
            u = d["first_u"] + i + r
            row = [part[r, j] for j in range(part.ncols())]
            args = _prepare(q, u, polys, curve, row, family)
            if library:
                ok = verify_quadratic(library, *args)
            else:
                local, h, hd, coords, lam, radicand = args
                field = _quadratic(radicand, fmpz)
                ok = verify_node(
                    {k: field(*v) for k, v in local.items()},
                    h,
                    hd,
                    [field(*v) for v in coords],
                    lam,
                )
            if not ok:
                return False
    return True


def check_bounds(family=PHASE):
    """Independent degrees before local products, radical reduction and clearing."""
    d, _ = _chart(family)
    data, packed, curves = _data(family)
    factor_q = [max(g.degree() for g in co) for co, _ in packed]
    factor_u = [len(co) - 1 for co, _ in packed]
    indices = {r for _, _, a, b in data["L"] for r in (a, b)}
    local = [
        max(
            sum(degrees[i] * power for i, power in data["products"][j][2])
            for j in indices
            if data["products"][j][0]
        )
        for degrees in (factor_q, factor_u)
    ]
    cq = max(p.degree() for co, _ in curves for p in co)
    cu = max(len(co) - 1 for co, _ in curves)
    q = sp.Symbol("q")
    hh = {sp.cancel(z) for z in density(_face(q, family)).values()}
    hd = sp.lcm([z.as_numer_denom()[1] for z in hh])
    dh = max(sp.degree(hd, q), *(sp.degree(sp.cancel(z * hd), q) for z in hh))
    # Four radical factors give at most G², so a global Gden² suffices.
    return (
        local == [d["local_degree_q"], d["local_degree_u"]]
        and (cq, cu, dh)
        == (d["curve_degree_q"], d["curve_degree_u"], d["slope_degree_q"])
        and d["degree_q"] + 3 * local[0] + dh + 2 * cq == d["residual_degree_q"]
        and d["degree_u"] + 3 * local[1] + 2 * cu == d["residual_degree_u"]
    )


def verify(workers=4, temporary_parent=None, *, family=PHASE):
    """Reconstruct from pivot minors, transpose the grid, then check both field coefficients."""
    d, _ = _chart(family)
    if not check_bounds(family):
        raise ValueError("Incorrect independent residual bounds")
    q0 = d["first_q"]
    if not scalar_polynomial(d["den_q"])(q0):
        raise ValueError("Zero normalization at the base node")
    with TemporaryDirectory(
        prefix="rule54-phase-tangent-", dir=temporary_parent
    ) as folder:
        library = compile_checker(folder)
        exact_map(
            _base_line,
            [(q, folder, family) for q in range(q0, q0 + d["degree_q"] + 1)],
            workers,
        )
        exact_map(
            _extend_q, [(k, folder, family) for k in range(d["degree_u"] + 1)], workers
        )
        results = exact_map(
            _check_q,
            [
                (q, folder, library, family)
                for q in range(q0, q0 + d["residual_degree_q"] + 1)
            ],
            workers,
        )
    return all(results), len(results) * (d["residual_degree_u"] + 1)
