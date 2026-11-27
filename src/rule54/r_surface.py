"""Tensor-product interpolation certificate for the RLL equation at fixed s=1/2.

The compact formula stores scalar normalizations. Its grid matrices are the
specified exact Cramer solutions of the pivot blocks; no fit occurs in the
verifier. The finite grid used to verify the result extends past the residual
degree in each of its two independent spectral coordinates.
"""

from functools import lru_cache
from math import comb
from .exact_jobs import exact_map
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz, fmpz_mat
from .charges import certificate
from .r_line import _integer_lax
from .r_matrix import _join, _coefficient_rows, _equation, verify_rll


@lru_cache(maxsize=1)
def _local_polynomials():
    return _integer_lax(certificate("rotation_1_2")["L"])


@lru_cache(maxsize=220)
def local(point):
    values = {ij: p(point) for ij, p in _local_polynomials().items()}
    scale = fmpz(0)
    for v in values.values():
        scale = scale.gcd(v)
    return {ij: v // scale for ij, v in values.items() if v}


@lru_cache(maxsize=1)
def setup():
    meta = certificate("r_pivots")
    blocks = meta["blocks"]
    support = {j for cols, _ in blocks for j in cols} | {meta["anchor"]}
    return meta["anchor"], blocks, support, sorted(support)


def cramer(x, y):
    """The normalized 3422 Cramer coordinates at (w_u,w_v)=(x,y)."""
    return cramer_from_blocks(local(x), local(y))


def cramer_from_blocks(u, v):
    anchor, blocks, support, keys = setup()
    gs, hs = _coefficient_rows(_join(v, u), _join(u, v))
    sol = {anchor: fmpq(1)}
    for cols, rows in blocks:
        eq = [_equation(row, gs, hs, support) for row in rows]
        current = set(cols)
        rhs = [
            -sum(c * sol[j] for j, c in row.items() if j not in current and c)
            for row in eq
        ]
        if len(cols) == 1:
            j = cols[0]
            sol[j] = fmpq(rhs[0]) / eq[0][j]
        else:
            m = fmpq_mat([[row.get(j, 0) for j in cols] for row in eq])
            z = m.solve(fmpq_mat([[v] for v in rhs]))
            sol.update({j: z[i, 0] for i, j in enumerate(cols)})
    return [sol[j] for j in keys]


def scalar_polynomial(records):
    return fmpq_poly([fmpq(n, d) for n, d in records])


def integer_samples(table):
    """Clear one rational scale for a whole rectangular sample table."""
    scale = fmpz(1)
    for row in table:
        for c in row:
            scale = scale.lcm(c.denominator)
    return scale, fmpz_mat(
        [[c.numerator * (scale // c.denominator) for c in row] for row in table]
    )


def extrapolate(mat, extra, offset=0):
    """Extend evaluations at consecutive integers by the Lagrange formula."""
    size = mat.nrows()
    coeff = [
        [
            (-1) ** (size - 1 - j) * comb(i, j) * comb(i - j - 1, size - 1 - j)
            for j in range(size)
        ]
        for i in range(size + offset, size + offset + extra)
    ]
    return fmpz_mat(coeff) * mat


def base_line(data, idx):
    """All x samples on one base y line, up to an explicitly returned scale."""
    y = data["first_v"] + idx
    nv = data["degree_u"] + 1
    x0 = data["first_u"]
    norm = scalar_polynomial(data["column_anchor"])(y)
    den = scalar_polynomial(data["line_anchors"][idx])
    scale = norm / den(x0)
    samples = []
    for x in range(x0, x0 + nv):
        factor = den(x) * scale
        samples.append([v * factor for v in cramer(x, y)])
    common, initial = integer_samples(samples)
    extension = extrapolate(initial, data["lax_degree"])
    return common, initial, extension


def verify_column(data, x, scales, rows):
    """At a given x verify every y-node, using 42-degree interpolation in y."""
    _, _, _, keys = setup()
    base = fmpz(1)
    for s in scales:
        base = base.lcm(s)
    initial = fmpz_mat(
        [[fmpz(value) * (base // s) for value in row] for row, s in zip(rows, scales)]
    )
    extension = extrapolate(initial, data["lax_degree"])
    u = local(x)
    for i in range(initial.nrows() + extension.nrows()):
        mat, j = (
            (initial, i) if i < initial.nrows() else (extension, i - initial.nrows())
        )
        r = {divmod(k, 256): mat[j, h] for h, k in enumerate(keys) if mat[j, h]}
        v = local(data["first_v"] + i)
        if not verify_rll(_join(v, u), _join(u, v), r):
            return False, i
    return True, None


def evaluate(data, x, y):
    """Evaluate the bivariate polynomial matrix directly from its finite formula."""
    import sympy as sp

    x, y = map(sp.Rational, (x, y))

    def lagrange(t, nodes):
        if t in nodes:
            return [fmpq(int(t == node)) for node in nodes]
        values = []
        for a in nodes:
            c = sp.prod((t - b) / (a - b) for b in nodes if b != a)
            values.append(fmpq(int(c.p), int(c.q)))
        return values

    xs = list(range(data["first_u"], data["first_u"] + data["degree_u"] + 1))
    ys = list(range(data["first_v"], data["first_v"] + data["degree_v"] + 1))
    lx, ly = lagrange(x, xs), lagrange(y, ys)
    anchor = scalar_polynomial(data["column_anchor"])
    _, _, _, keys = setup()
    result = [fmpq(0)] * len(keys)
    for j, (v, weight) in enumerate(zip(ys, ly)):
        if not weight:
            continue
        den = scalar_polynomial(data["line_anchors"][j])
        row_scale = weight * anchor(v) / den(xs[0])
        for u, other in zip(xs, lx):
            if other:
                factor = row_scale * other * den(u)
                result = [a + factor * b for a, b in zip(result, cramer(u, v))]
    return sp.SparseMatrix(
        256,
        256,
        {
            divmod(k, 256): sp.Rational(int(v.numerator), int(v.denominator))
            for k, v in zip(keys, result)
            if v
        },
    )


def _write_grid_line(task):
    """Spool one independent interpolation line for the subsequent transpose."""
    import pickle
    from pathlib import Path

    data, idx, directory = task
    scale, initial, extension = base_line(data, idx)
    for x in range(initial.nrows() + extension.nrows()):
        mat, i = (
            (initial, x) if x < initial.nrows() else (extension, x - initial.nrows())
        )
        row = [int(mat[i, j]) for j in range(mat.ncols())]
        with (Path(directory) / f"{x}_{idx}").open("wb") as stream:
            pickle.dump((int(scale), row), stream, protocol=5)


def _read_grid_column(task):
    import pickle
    from pathlib import Path

    data, idx, directory = task
    rows, scales = [], []
    for j in range(data["degree_v"] + 1):
        path = Path(directory) / f"{idx}_{j}"
        with path.open("rb") as stream:
            scale, row = pickle.load(stream)
        scales.append(scale)
        rows.append(row)
    return verify_column(data, data["first_u"] + idx, scales, rows)


def verify_surface(data, workers=5):
    """Return (all RLL residuals vanish, number of nodes, determinant residue).

    Uses about 1.7 GiB of transient disk space for the exact interpolation grid.
    The calling process owns every worker and the temporary directory.
    """
    from tempfile import TemporaryDirectory
    from .r_matrix import determinant_witness

    if max(p.degree() for p in _local_polynomials().values()) != data["lax_degree"]:
        raise ValueError("The claimed local tensor degree is incorrect")
    nu = data["degree_u"] + data["lax_degree"] + 1
    nv = data["degree_v"] + data["lax_degree"] + 1
    with TemporaryDirectory(prefix="rule54-r-surface-") as directory:
        exact_map(
            _write_grid_line,
            ((data, j, directory) for j in range(data["degree_v"] + 1)),
            workers,
        )
        statuses = exact_map(
            _read_grid_column, ((data, j, directory) for j in range(nu)), workers
        )
    witness = data["rank_witness"]
    r = evaluate(data, witness["x"], witness["y"])
    return all(ok for ok, _ in statuses), nu * nv, determinant_witness(r, witness["p"])
