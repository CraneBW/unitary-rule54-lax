"""Native spectral Taylor coefficients at generic four-parameter faces.

The chart a=1, b,c,p=ad has three free variables. The certified diagonal
rescaling restores a. All products are over Q[b,c,p] before the final division.
"""

from .core_curve import RING, THREE, _Fraction, _factor, _system, _weights
from .reconstruct import _bilinear_rows, _supports
from .charges import certificate


def _lcm(first, second):
    if first == second or second == 1:
        return first
    return first * (second // first.gcd(second))


def _clear_fractions(entries, ring):
    common = ring.constant(1)
    for entry in entries:
        if entry:
            common = _lcm(common, entry.denominator)
    return [v.numerator * (common // v.denominator) for v in entries], common


def _eliminate_terms(target, source, scale):
    for key, coeff in source.items():
        item = scale * coeff
        new = target[key] - item if key in target else -item
        if new:
            target[key] = new
        else:
            target.pop(key, None)


def _inverse(steps, size, field):
    """Sparse rows of the inverse, with one common deformation denominator."""
    one = _Fraction(field.constant(1))
    rhs = [{i: one} for i in range(len(steps))]
    for r, _, pivot, _, multipliers in steps:
        row = {j: v / pivot for j, v in rhs[r].items()}
        rhs[r] = row
        for i, v in multipliers.items():
            _eliminate_terms(rhs[i], row, v)
    answers = [{} for _ in range(size)]
    for r, c, _, upper, _ in reversed(steps):
        row = rhs[r]
        for k, coeff in upper.items():
            _eliminate_terms(row, answers[k], coeff)
        answers[c] = row
    coefficients, common = _clear_fractions(
        [z for r in answers for z in r.values()], field
    )
    it = iter(coefficients)
    return [[(k, next(it)) for k in row] for row in answers], common


def _primitive(values, denominator):
    divisor = denominator
    for x in values:
        if x and divisor != 1:
            divisor = divisor.gcd(x)
    if divisor != 1:
        return [v // divisor for v in values], denominator // divisor
    return values, denominator


def _coefficient_system(field):
    jac, _, initial = _system(field)
    size = len(initial[0])
    inv, jden = _inverse(_factor(jac), size, field)
    weights = _weights(field)
    zero = field.constant(0)
    nl = len(_supports()[0])
    rows = []
    selected = certificate("elliptic_pivots")["rows"]
    ordered = _bilinear_rows(full=True)
    row_index = {key: i for i, key in enumerate(ordered)}
    pairs = {}
    pair_keys = []
    for equation in ordered.values():
        line = []
        for (i, j), coeffs in equation.items():
            w = zero + sum(v * c for v, c in zip(weights, coeffs))
            if w:
                key = (nl + i, j)
                if key not in pairs:
                    pairs[key] = len(pairs)
                    pair_keys.append(key)
                line.append((pairs[key], w))
        rows.append(line)
    series = [_clear_fractions(s, field) for s in initial]
    return inv, jden, rows, pair_keys, [row_index[i] for i in selected], series


def generic_jet(order=8, *, normalized_core=False):
    """Return the verified L,B Taylor vectors (numerators, common denominator).

    With normalized_core=False the symbolic variables are (b,c,p) at a=1.
    With normalized_core=True they are (x,y) at (1,1,-x,y).
    """
    if order < 1:
        raise ValueError("The regular tangent is specified at positive order")
    field = RING if normalized_core else THREE
    inv, jden, rows, pairs, piv, series = _coefficient_system(field)
    zero, one = field.constant(0), field.constant(1)
    initial, d0 = series[0]
    first, _ = series[1]

    def contract(products):
        return [sum((w * products[k] for k, w in line), zero) for line in rows]

    if any(contract([initial[i] * initial[j] for i, j in pairs])) or any(
        contract([initial[i] * first[j] + first[i] * initial[j] for i, j in pairs])
    ):
        raise ArithmeticError("The regular half step or first tangent failed")
    for n in range(2, order + 1):
        denominators = [series[i][1] * series[n - i][1] for i in range(1, n)]
        rhs_den = one
        for d in denominators:
            rhs_den = _lcm(rhs_den, d)
        factors = [rhs_den // d for d in denominators]
        products = [
            sum(
                (
                    series[k][0][i] * series[n - k][0][j] * factors[k - 1]
                    for k in range(1, n)
                ),
                zero,
            )
            for i, j in pairs
        ]
        rhs = [-z for z in contract(products)]
        selected = [rhs[i] for i in piv]
        answer = [sum((v * selected[k] for k, v in row), zero) for row in inv]
        # Raw denominators on the two sides are d0*jden*rhs_den and rhs_den.
        left = contract(
            [initial[i] * answer[j] + answer[i] * initial[j] for i, j in pairs]
        )
        scale = d0 * jden
        if any(
            value != expected * scale for value, expected in zip(left, rhs, strict=True)
        ):
            raise ArithmeticError(f"Full half-step identity failed in degree {n}")
        series.append(_primitive(answer, jden * rhs_den))
    return series


def native_lax_jet(params, order=12):
    """Evaluate the normalized certified finite jet at a rational nonsingular face."""
    import sympy as sp
    from .reconstruct import _taylor
    from .deformation_lift import lift_tensor

    a, b, c, d = map(sp.Rational, params)
    if not a or order < 0 or order > 12:
        raise ValueError("Expected a nonzero a and a certified order from 0 to 12")
    support, _ = _supports()
    base = _taylor((1, b, c, a * d), max(1, order))
    return tuple(
        lift_tensor(
            sp.SparseMatrix(
                64,
                64,
                {
                    ij: sp.Rational(int(value.numerator), int(value.denominator))
                    for ij, value in zip(support, vector)
                    if value
                },
            ),
            a,
            "L",
        )
        for vector in base[: order + 1]
    )
