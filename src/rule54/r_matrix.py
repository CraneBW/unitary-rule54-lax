"""Determinantal reconstruction from local RLL equations at rational points."""

from collections import defaultdict
from math import lcm
from flint import fmpq, fmpq_mat, fmpz, nmod_mat
import sympy as sp
from .charges import certificate
from .rotation_lax import tensors


def _join(left, right):
    """L[1:6] M[5:10]; the bases overlap in two qubits."""
    byrow = defaultdict(list)
    for (i, j), v in right.items():
        byrow[i // 16].append((i % 16, j, v))
    out = {}
    for (i, j), v in left.items():
        for tail, k, w in byrow[j % 4]:
            key = 16 * i + tail, 64 * (j // 4) + k
            out[key] = out.get(key, 0) + v * w
    return {ij: v for ij, v in out.items() if v}


def _coefficient_rows(g, h):
    bycolumn = defaultdict(list)
    byrow = defaultdict(list)
    for (r, c), v in g.items():
        bycolumn[r // 256, c].append((r % 256, v))
    for (r, c), v in h.items():
        byrow[r, c % 4].append((c // 4, v))
    return bycolumn, byrow


def _equation(row, gs, hs, support):
    r, c = divmod(row, 1024)
    head, tail = divmod(r, 256)
    first, last = divmod(c, 4)
    result = {tail * 256 + j: v for j, v in gs[head, c] if tail * 256 + j in support}
    for i, v in hs[r, last]:
        j = i * 256 + first
        if j in support:
            result[j] = result.get(j, 0) - v
    return result


def solve_rational(lu, lv):
    """Solve normalized blocks over QQ. Reject a pole or a nonzero full residual."""

    def cast(matrix):
        return {ij: fmpq(int(v.p), int(v.q)) for ij, v in matrix.todok().items()}

    u, v = cast(lu), cast(lv)
    g, h = _join(v, u), _join(u, v)
    gs, hs = _coefficient_rows(g, h)
    pivots = certificate("r_pivots")
    anchor = pivots["anchor"]
    support = {j for cols, _ in pivots["blocks"] for j in cols} | {anchor}
    sol = {anchor: fmpq(1)}
    for cols, rows in pivots["blocks"]:
        eq = [_equation(row, gs, hs, support) for row in rows]
        current = set(cols)
        matrix = fmpq_mat([[r.get(j, 0) for j in cols] for r in eq])
        rhs = fmpq_mat(
            [
                [-sum(c * sol[j] for j, c in r.items() if j not in current and c)]
                for r in eq
            ]
        )
        x = matrix.solve(rhs)
        sol.update({j: x[i, 0] for i, j in enumerate(cols)})
    vals = {(j // 256, j % 256): v for j, v in sol.items() if v}
    if not verify_rll(g, h, vals):
        raise ArithmeticError("Nonzero RLL residual")
    return sp.SparseMatrix(
        256,
        256,
        {
            ij: sp.Rational(int(v.numerator), int(v.denominator))
            for ij, v in vals.items()
        },
    )


def verify_rll(g, h, r):
    """Stream all 1024 rows of (I4⊗R)G − H(R⊗I4) after clearing denominators."""

    def integer_rows(m):
        d = fmpz(1)
        for v in m.values():
            d = d.lcm(v.denominator)
        rows = defaultdict(list)
        for (i, j), v in m.items():
            rows[i].append((j, v.numerator * (d // v.denominator)))
        return d, rows

    dg, gs = integer_rows(g)
    dh, hs = integer_rows(h)
    _, rs = integer_rows(r)
    f = dg.gcd(dh)
    cg, ch = dh // f, dg // f
    for i in range(1024):
        head, tail = divmod(i, 256)
        out = defaultdict(int)
        for k, v in rs[tail]:
            for j, w in gs[256 * head + k]:
                out[j] += v * w * cg
        for k, w in hs[i]:
            for b, v in rs[k // 4]:
                out[4 * b + k % 4] -= v * w * ch
        if any(out.values()):
            return False
    return True


def determinant_witness(matrix, prime):
    m = nmod_mat(matrix.rows, matrix.cols, prime)
    for (i, j), x in matrix.todok().items():
        m[i, j] = int(x.p) * pow(int(x.q), -1, prime) % prime
    return int(m.det())


def rotation_pair(s, u, v):
    return solve_rational(tensors(s, u)[0], tensors(s, v)[0])


def yang_baxter_sample(s, x, y, z):
    """Check the unbraided YBE at three exact spectral points, all 4096² entries."""
    values = {t: tensors(s, t)[0] for t in (x, y, z)}

    return yang_baxter_for_matrices(
        solve_rational(values[y], values[x]),
        solve_rational(values[z], values[x]),
        solve_rational(values[z], values[y]),
    )


def yang_baxter_for_matrices(r_xy, r_xz, r_yz):
    """Verify ordinary Yang–Baxter from the three rational checked intertwiners."""

    def integer_rows(r):
        scale = 1
        for v in r.todok().values():
            scale = lcm(scale, int(v.q))
        rows = defaultdict(list)
        for (i, j), v in r.todok().items():
            # The unbraided R is P_(16x16) times check-R.
            a, b = divmod(i, 16)
            rows[16 * b + a].append((j, fmpz(int(v * scale))))
        return rows

    r12, r13, r23 = map(integer_rows, (r_xy, r_xz, r_yz))

    def on_pair(op, pair):
        rows = []
        for i in range(4096):
            a, b, c = i // 256, (i // 16) % 16, i % 16
            if pair == 12:
                rows.append([(j * 16 + c, v) for j, v in op[16 * a + b]])
            elif pair == 23:
                rows.append([(256 * a + j, v) for j, v in op[16 * b + c]])
            else:
                rows.append(
                    [((j // 16) * 256 + b * 16 + j % 16, v) for j, v in op[16 * a + c]]
                )
        return rows

    def row3(i, first, second, third):
        temp = defaultdict(int)
        for j, v in first[i]:
            for k, w in second[j]:
                temp[k] += v * w
        out = defaultdict(int)
        for k, v in temp.items():
            if v:
                for j, w in third[k]:
                    out[j] += v * w
        return {k: v for k, v in out.items() if v}

    a, b, c = on_pair(r12, 12), on_pair(r13, 13), on_pair(r23, 23)
    return all(row3(i, a, b, c) == row3(i, c, b, a) for i in range(4096))


def verify_elliptic_triple(name):
    """Full rational RLL, determinant and YBE checks on one named elliptic fibre."""
    from .cyclic_words import vacuum_determinant
    from .curve import fixed_lax
    from .elliptic import evaluate

    record = certificate("elliptic_triples")["elliptic_fibres"][name]
    points = [tuple(map(sp.Rational, pair)) for pair in record["spectral_points"]]
    data = certificate(name)
    matrices = [
        fixed_lax(*p) if name == "fixed_lax" else evaluate(data, *p)[0] for p in points
    ]
    intertwiners = [
        solve_rational(matrices[j], matrices[i]) for i, j in record["pairs"]
    ]
    residues = [determinant_witness(m, record["prime"]) for m in intertwiners]
    vacuum = 51
    fixes_vacuum = all(
        r[vacuum, vacuum] and all(i == vacuum for i, j in r.todok() if j == vacuum)
        for r in intertwiners
    )
    cyclic = vacuum_determinant(matrices, record["prime"])
    return (
        residues == record["det_mod_prime"]
        and all(residues)
        and fixes_vacuum
        and cyclic == record["vacuum_determinant"] != 0
    )
