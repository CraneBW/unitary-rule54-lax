"""Linear reconstruction of a six-spin density from periodic commutators."""

from collections import defaultdict
from functools import lru_cache
from flint import fmpq, fmpq_mat, nmod_mat
import sympy as sp
from .model import floquet, _embed_map
from .charges import certificate


@lru_cache(maxsize=1)
def basis():
    """All matrix units diagonal on the endpoint qubits, with no interior ansatz."""
    return [(i, j) for i in range(64) for j in range(64) if not ((i ^ j) & 33)]


def commutator_rows(params, sizes=(6, 8), *, modulus=None, generator=floquet):
    """Commutator of a specified generator with the translates of an unknown density."""
    rows = {}
    for n in sizes:
        by_in, by_out = defaultdict(list), defaultdict(list)
        for (out, inp), q in generator(n, params).todok().items():
            v = (
                fmpq(int(q.p), int(q.q))
                if modulus is None
                else int(q.p) * pow(int(q.q), -1, modulus) % modulus
            )
            by_in[inp].append((out, v))
            by_out[out].append((inp, v))
        offsets = [_embed_map(n, 6, p) for p in range(0, n, 2)]
        for j, (r, c) in enumerate(basis()):
            col = defaultdict(int)
            for loc, external in offsets:
                for ex in external:
                    a, b = loc[r] | ex, loc[c] | ex
                    for out, w in by_in[a]:
                        col[out, b] += w
                    for inp, w in by_out[b]:
                        col[a, inp] -= w
            for (r0, c0), v in col.items():
                if modulus is not None:
                    v %= modulus
                if v:
                    rows.setdefault((n, r0, c0), {})[j] = v
    return rows


def pivot_determinant(params, data, *, generator=floquet):
    """Single finite-field image of the specified generic polynomial minor."""
    p = data["prime"]
    rows = commutator_rows(params, modulus=p, generator=generator)
    cols = data["columns"]
    m = nmod_mat([[rows[tuple(k)].get(j, 0) for j in cols] for k in data["rows"]], p)
    return int(m.det())


def reconstruct_density(params):
    """Solve the recorded periodic commutator rows on the paper's normalization."""
    params = tuple(map(sp.Rational, params))
    data = certificate("q6_pivots")
    cols = data["columns"]
    rows = commutator_rows(params)
    from .model import PARAMETERS

    sub = dict(zip(PARAMETERS, params, strict=True))
    namespace = {str(k): k for k in PARAMETERS}
    norm = {
        j: sp.sympify(expr, locals=namespace).xreplace(sub)
        for j, expr in data["nonzero_anchors"]
    }

    def qq(v):
        return fmpq(int(v.p), int(v.q))

    aq = {j: qq(v) for j, v in norm.items()}
    selected = [rows.get(tuple(key), {}) for key in data["rows"]]
    m = fmpq_mat([[r.get(j, 0) for j in cols] for r in selected])
    z = fmpq_mat([[-sum(v * aq[j] for j, v in r.items() if j in aq)] for r in selected])
    x = m.solve(z)
    for k, j in enumerate(cols):
        v = x[k, 0]
        if v:
            norm[j] = sp.Rational(int(v.numerator), int(v.denominator))
    return sp.SparseMatrix(64, 64, {basis()[j]: v for j, v in norm.items()})
