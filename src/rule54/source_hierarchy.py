"""Match the first three source densities by regular transformations of a closed row."""

import sympy as sp

from .charges import source_lax_jet
from .model import embed
from .physical_dressing import _divergence_gauge, _hard_gauge
from .short_rings import current


def _input_wall(index):
    """One wall-current contribution, read from the previous and current input cells."""
    previous_even, odd, even = (index >> 2) & 1, (index >> 1) & 1, index & 1
    return (odd ^ even) - (previous_even ^ odd)


def _period_three(local):
    return sum((embed(local, 6, k) for k in (0, 2, 4)), sp.SparseMatrix.zeros(64))


def _endpoint_difference(matrix, out, inp):
    return sum(
        (-1) ** (left + right)
        * matrix[32 * left + 2 * out + right, 32 * left + 2 * inp + right]
        for left in range(2)
        for right in range(2)
    )


def _decompose(delta, h):
    # The vacuum and a nonzero-current word distinguish the scalar and current.
    j = next(i for i in range(64) if current(i, 6))
    hj, dj = _period_three(h), _period_three(delta)
    walls = [current(i, 6) for i in range(64)]
    eye = sp.SparseMatrix.eye(64)
    reparam = None
    for out, inp in ((3, 12), (12, 3)):
        # These two endpoint differences of h are -64*a^4 and -64*d^4/det(F)^3.
        witness = sp.cancel(_endpoint_difference(h, out, inp))
        if witness:
            reparam = sp.cancel(_endpoint_difference(delta, out, inp) / witness)
            break
    if reparam is None:
        wall = sp.SparseMatrix.diag(*walls)

        def residual(m):
            slope = (m[j, j] - m[0, 0]) / walls[j]
            return m - m[0, 0] * eye - slope * wall

        hr, dr = residual(hj), residual(dj)
        pivot = next((key for key, v in hr.todok().items() if sp.cancel(v)), None)
        reparam = sp.cancel(dr[pivot] / hr[pivot]) if pivot is not None else sp.S.Zero
    rem = dj - reparam * hj
    scalar = sp.cancel(rem[0, 0] / 3)
    twist = sp.cancel((rem[j, j] - rem[0, 0]) / walls[j])
    density_wall = sp.SparseMatrix.diag(*map(_input_wall, range(64)))
    exact = delta - reparam * h - scalar * eye - twist * density_wall
    gauge = _divergence_gauge(exact.applyfunc(sp.cancel))
    return scalar, twist, reparam, gauge


def source_normalization(jets, params):
    """Return the quadratic and cubic scalar, wall, coordinate and virtual gauges.

    Input jets are Taylor coefficients (without factorials) of a regular
    endpoint-diagonal row through degree three, with the published first derivative.
    Each decomposition verifies its local divergence as an exact matrix identity.
    """
    source = source_lax_jet(params)
    if len(jets) < 4 or jets[0] != source[0] or jets[1] != source[1]:
        raise ValueError("Expected a regular cubic jet with the published tangent")
    h = source[1]
    quadratic = _decompose(source[2] - jets[2], h)
    scalar, twist, reparam, gauge = quadratic
    wall = sp.SparseMatrix.diag(*map(_input_wall, range(64)))
    cell = sp.SparseMatrix.eye(4)
    new_cubic = (
        jets[3]
        + 2 * reparam * jets[2]
        + scalar * h
        + twist * h * wall
        + h * sp.kronecker_product(gauge, cell)
        - sp.kronecker_product(cell, gauge) * h
    )
    return quadratic, _decompose(source[3] - new_cubic, h)


def source_normalized_lax(evaluate, u, steps):
    """Apply the exact two regular transformations to an existing spectral Lax tensor.

    The callback evaluates the original tensor on the desired local curve branch.
    Its argument may be a rational uniformizer or the abscissa of an elliptic point.
    """
    u = sp.sympify(u)
    if len(steps) != 2:
        raise ValueError("Supply the quadratic and cubic normalization steps")
    args = [u, u]
    # The outer cubic transformation changes the input of the inner quadratic one.
    args[0] = u + steps[1][2] * u**3
    result = evaluate(args[0] + steps[0][2] * args[0] ** 2)
    for k, arg, (scalar, twist, _, gauge) in zip((2, 3), args, steps, strict=True):
        v = arg**k
        base = 1 + twist * v
        diagonal = sp.SparseMatrix.diag(*(base ** _input_wall(i) for i in range(64)))
        result = _hard_gauge(
            (1 + scalar * v) * result * diagonal, sp.SparseMatrix.eye(16) + v * gauge
        )
    return result
