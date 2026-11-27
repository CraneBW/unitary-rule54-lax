"""Transport exact local identities by rescaling the two diagonal face entries."""

from collections import defaultdict
from functools import lru_cache
import sympy as sp
from .charges import certificate, density
from .conservation import pad
from .gauge import soliton_weight
from .model import PARAMETERS, rotation
from .rotation_lax import tensors
from .transfer import transfer, uncheck


def open_chain_potential(word, width):
    """One-based, staggered bond polarization with open ends."""
    bits = [(word >> (width - j)) & 1 for j in range(1, width + 1)] + [0]
    return sum(
        (-1) ** j * (-bits[j - 1] + 2 * j * bits[j - 1] * bits[j])
        for j in range(1, width + 1)
    )


@lru_cache(maxsize=None)
def _weights(name):
    if name == "B":
        return {(i, j): k for i, j, k in certificate("deformation_lift")["B"]}
    if name == "L":
        width = 6
        support = [(i, j) for i, j, *_ in certificate("rotation_family")["L"]]
    elif name == "X":
        from .r_surface import setup

        width = 8
        support = [divmod(j, 256) for j in setup()[3]]
    else:
        raise ValueError("Unknown local tensor")
    values = [open_chain_potential(i, width) for i in range(1 << width)]
    return {(i, j): values[i] - values[j] for i, j in support}


def lift_tensor(matrix, scale, name):
    """Lift L, B or the Sutherland solution X to (scale*a,b,c,d/scale)."""
    scale = sp.sympify(scale)
    if scale == 0 or name not in ("L", "B", "X"):
        raise ValueError(
            "A nonzero diagonal scale and a known local tensor are required"
        )
    weights = _weights(name)
    return sp.SparseMatrix(
        matrix.rows,
        matrix.cols,
        {ij: v * scale ** weights[ij] for ij, v in matrix.todok().items()},
    )


def _product_degrees(left, right):
    by_row = defaultdict(list)
    for (k, j), degrees in right.items():
        by_row[k].append((j, degrees))
    out = defaultdict(set)
    for (i, k), first in left.items():
        for j, second in by_row[k]:
            out[i, j].update(a + b for a in first for b in second)
    return out


def check_lift():
    """Check all seven-spin paths, ten-spin potentials and exact density degrees."""
    data = certificate("deformation_lift")
    lax, half, tangent = (_weights(x) for x in ("L", "B", "X"))
    gate = {(0, 0): 1, (2, 2): -1, (0, 2): 0, (2, 0): 0}
    gate.update({(i ^ 2, i): 0 for i in (1, 3, 4, 5, 6, 7)})

    def local(entries, width, start):
        return pad(
            {ij: {v} for ij, v in entries.items()}, width, start, 7 - width - start
        )

    left = _product_degrees(
        local(half, 5, 2), _product_degrees(local(lax, 6, 0), local(gate, 3, 4))
    )
    right = _product_degrees(
        local(gate, 3, 0), _product_degrees(local(lax, 6, 1), local(half, 5, 0))
    )
    endpoints = left.keys() | right.keys()
    if len(endpoints) != data["half_equation_distinct_endpoint_entries"] or any(
        len(left[ij] | right[ij]) != 1 for ij in endpoints
    ):
        return False
    inverse_gate = {ij: {-v} for ij, v in gate.items()}
    regular = _product_degrees(pad(inverse_gate, 3, 0, 2), pad(inverse_gate, 3, 2, 0))
    if len(regular) != data["B_at_zero_checked_paths"] or any(
        weights != {half[ij]} for ij, weights in regular.items()
    ):
        return False
    potential = [open_chain_potential(i, 10) for i in range(1024)]
    for table, width, starts in [(lax, 6, (0, 2, 4)), (tangent, 8, (0, 2))]:
        for start in starts:
            grades = pad(table, width, start, 10 - width - start)
            if any(potential[i] - potential[j] != v for (i, j), v in grades.items()):
                return False
    a, _, _, d = PARAMETERS
    return all(
        sp.cancel(a * h.diff(a) - d * h.diff(d) - lax[ij] * h) == 0
        for ij, h in density().todok().items()
    )


def dressed_transfer(n, lax, diagonal_scale=1, gauge_root=1):
    """Transfer at (t*a,b/z²,c*z²,d/t) starting from a certified checked row."""
    if n < 2 or n % 2:
        raise ValueError("Expected a positive even spin length")
    t, z = map(sp.sympify, (diagonal_scale, gauge_root))
    if not t or not z:
        raise ValueError("Both scales must be nonzero")
    row = transfer(uncheck(lift_tensor(lax, t, "L")), 4, n // 2)
    weights = [soliton_weight(i, n) for i in range(1 << n)]
    return sp.SparseMatrix(
        row.rows,
        row.cols,
        {
            (i, j): v * z ** (weights[i] - weights[j])
            for (i, j), v in row.todok().items()
        },
    )


def dressed_rotation_transfer(n, s, w, diagonal_scale=1, gauge_root=1):
    """Commuting hierarchy from the rotation, including every SU(2) face."""
    return dressed_transfer(n, tensors(s, w)[0], diagonal_scale, gauge_root)


def dressed_negative_transfer(n, x, w, diagonal_scale=1, gauge_root=1):
    """Commuting hierarchy based at (2,3,x,(3*x-1)/2), of determinant -1."""
    return dressed_transfer(
        n, tensors(x, w, family="det_minus_core")[0], diagonal_scale, gauge_root
    )


def dressed_rotation_face(s, diagonal_scale=1, gauge_root=1):
    """Physical face of dressed_rotation_transfer, including both endpoint charts."""
    a, b, c, d = rotation(s)
    t, z = map(sp.sympify, (diagonal_scale, gauge_root))
    if not t or not z:
        raise ValueError("Both scales must be nonzero")
    return t * a, b / z**2, c * z**2, d / t


def check_determinant_grades():
    """Homogeneity of every native weight on both determinant hypersurfaces."""
    for family in ("det_plus_one", "det_minus_one"):
        data = certificate(family)
        grades = [
            {a - d for a, b, c, d, n in terms if n} for terms, _ in data["coefficients"]
        ]
        for name in ("L", "B"):
            expected = _weights(name)
            for i, j, num, den in data[name]:
                top = set().union(*(grades[k] for k in num))
                bottom = set().union(*(grades[k] for k in den))
                if (
                    len(top) != 1
                    or len(bottom) != 1
                    or top.pop() - bottom.pop() != expected[i, j]
                ):
                    return False
    return True
