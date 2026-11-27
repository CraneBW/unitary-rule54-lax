"""Verify the explicit two-deformation quartic from the exact regular jet."""

from collections import Counter, defaultdict
from flint import fmpq, fmpq_mpoly_ctx
from .charges import certificate
from .jets import field_density, half_step_jet
from .reconstruct import _bilinear_rows, _supports

RING = fmpq_mpoly_ctx.get(("x", "y"))
X, Y = RING.gens()
UNIT = RING.constant(1)


class _Fraction:
    """A reduced element of Q(x,y), with monic denominator."""

    __slots__ = ("numerator", "denominator")

    def __init__(self, numerator, denominator=None):
        one = numerator.context().constant(1)
        if denominator is None:
            denominator = one
        if not numerator:
            self.numerator, self.denominator = numerator, one
            return
        if denominator != 1:
            divisor = numerator.gcd(denominator)
            numerator, denominator = numerator // divisor, denominator // divisor
            unit = denominator.leading_coefficient()
            if unit != 1:
                numerator, denominator = numerator / unit, denominator / unit
        self.numerator, self.denominator = numerator, denominator

    def __bool__(self):
        return bool(self.numerator)

    def __neg__(self):
        return _Fraction(-self.numerator, self.denominator)

    def __add__(self, other):
        if not isinstance(other, _Fraction):
            if not other:
                return self
            other = _Fraction(self.numerator.context().constant(other))
        if not other:
            return self
        if not self:
            return other
        if self.denominator == other.denominator:
            return _Fraction(self.numerator + other.numerator, self.denominator)
        return _Fraction(
            self.numerator * other.denominator + other.numerator * self.denominator,
            self.denominator * other.denominator,
        )

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, _Fraction):
            return _Fraction(self.numerator * other, self.denominator)
        return _Fraction(
            self.numerator * other.numerator, self.denominator * other.denominator
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not other:
            raise ZeroDivisionError("Identically zero pivot")
        return _Fraction(
            self.numerator * other.denominator, self.denominator * other.numerator
        )

    def __eq__(self, other):
        if isinstance(other, _Fraction):
            return (
                self.numerator == other.numerator
                and self.denominator == other.denominator
            )
        return self.numerator == self.denominator * other


ZERO, ONE = _Fraction(RING.constant(0)), _Fraction(UNIT)


THREE = fmpq_mpoly_ctx.get(("b", "c", "p"))


def _pullback(polynomial, ring=RING):
    """Pull the four-variable numerator back to the requested deformation chart."""
    coeff = defaultdict(int)
    for (_, b, c, d), v in polynomial.terms():
        if ring == RING:
            coeff[int(c), int(d)] += (-1) ** int(c) * v
        else:
            coeff[int(b), int(c), int(d)] += v
    return ring.from_dict(dict(coeff))


def _entries(matrix, positions, ring, zero):
    den = _pullback(matrix.denominator, ring)
    return [
        _Fraction(_pullback(matrix.entries[ij], ring), den)
        if ij in matrix.entries
        else zero
        for ij in positions
    ]


def _weights(ring):
    if ring == RING:
        x, y = ring.gens()
        return 1, 1, -x, y, 1
    b, c, p = ring.gens()
    return 1, b, c, p, 1


def _system(ring=RING):
    lax, half = _supports()
    count = len(lax)
    table = certificate("elliptic_pivots")
    columns = set(table["columns"])
    zero, one = (_Fraction(ring.constant(i)) for i in (0, 1))
    identity = [one if i == j else zero for i, j in lax]
    tangent = _entries(field_density("q3"), lax, ring, zero)
    b0, b1 = [_entries(m, half, ring, zero) for m in half_step_jet(1)]
    weights = _weights(ring)
    paths, jacobian = [], {}
    for r, key in enumerate(table["rows"]):
        row, terms = {}, []
        for (i, j), coeff in _bilinear_rows()[key].items():
            weight = _Fraction(
                ring.constant(0) + sum(t * z for t, z in zip(weights, coeff))
            )
            if not weight:
                continue
            terms.append((count + i, j, weight))
            for column, value in (
                (count + i, weight * identity[j]),
                (j, weight * b0[i]),
            ):
                if column in columns and value:
                    new = row.get(column, zero) + value
                    if new:
                        row[column] = new
                    else:
                        row.pop(column, None)
        paths.append(terms)
        jacobian[r] = row
    return jacobian, paths, [identity + b0, tangent + b1]


def _factor(jacobian):
    """Sparse Gaussian elimination, retaining all multipliers for later jet orders."""
    steps = []
    while jacobian:
        counts = Counter(column for row in jacobian.values() for column in row)
        _, r, c = min(
            ((len(row) - 1) * (counts[k] - 1), i, k)
            for i, row in jacobian.items()
            for k in row
        )
        pivot = jacobian.pop(r)
        value = pivot.pop(c)
        upper = {k: z / value for k, z in pivot.items()}
        factors = {}
        for i, row in jacobian.items():
            if c not in row:
                continue
            factor = row.pop(c)
            factors[i] = factor
            for k, z in upper.items():
                term = factor * z
                entry = row[k] - term if k in row else -term
                if entry:
                    row[k] = entry
                else:
                    row.pop(k, None)
        steps.append((r, c, value, upper, factors))
    return steps


def _solve(steps, rhs, number_of_coordinates):
    answer = [ZERO] * number_of_coordinates
    for r, _, pivot, _, multipliers in steps:
        rhs[r] = rhs[r] / pivot
        for i, coefficient in multipliers.items():
            rhs[i] = rhs[i] - coefficient * rhs[r]
    for r, c, _, upper, _ in reversed(steps):
        answer[c] = rhs[r] - sum(z * answer[k] for k, z in upper.items())
    return answer


def _regular_jet():
    jacobian, paths, series = _system()
    steps = _factor(jacobian)
    if len(steps) != 301:
        raise ArithmeticError("The full normalized Jacobian is required")
    for degree in range(2, 8):
        rhs = [
            -sum(
                weight
                * sum(series[k][i] * series[degree - k][j] for k in range(1, degree))
                for i, j, weight in row
            )
            for row in paths
        ]
        series.append(_solve(steps, rhs, len(series[0])))
    lax, half = _supports()
    index = len(lax) + half.index((0, 0))
    return [row[index] for row in series]


def _curve_from_jet(b, one, zero):
    """Recover a quadratic equation and test it at every supplied Taylor order."""
    square = [sum(b[k] * b[n - k] for k in range(n + 1)) for n in range(len(b))]
    matrix = [
        [one if i == j else zero for j in range(4)]
        + [b[i - j] if i >= j else zero for j in range(3)]
        + [square[i], -square[i - 1] if i else zero]
        for i in range(8)
    ]
    for i in range(8):
        k = next(j for j in range(i, 8) if matrix[j][i])
        matrix[i], matrix[k] = matrix[k], matrix[i]
        pivot = matrix[i][i]
        matrix[i] = [v / pivot for v in matrix[i]]
        for k in range(8):
            if k != i and matrix[k][i]:
                factor = matrix[k][i]
                matrix[k] = [a - factor * v for a, v in zip(matrix[k], matrix[i])]
    coefficients = [matrix[i][-1] for i in range(8)] + [one]
    p0, p1, p2 = coefficients[:4], coefficients[4:7], coefficients[7:]

    def convolution(first, second, k):
        return sum(
            a * b
            for i, a in enumerate(first)
            for j, b in enumerate(second)
            if i + j == k
        )

    discriminant = [
        convolution(p1, p1, k) - 4 * convolution(p0, p2, k) for k in range(5)
    ]

    for i in range(len(b)):
        if (
            (p0[i] if i < len(p0) else zero)
            + convolution(p1, b, i)
            + convolution(p2, square, i)
        ):
            raise ArithmeticError(f"Scalar quadratic relation failed at degree {i}")
    return discriminant


def verify_core_curve():
    """Identify all five coefficients of the normalized quartic over Q(x,y)."""
    discriminant = _curve_from_jet(_regular_jet(), ONE, ZERO)

    def decode(block):
        return RING.from_dict({(i, j): fmpq(v) for i, j, v in block})

    data = certificate("complex_core_quartic")
    expected = data["normalized_g_coefficients"]
    if not all(
        value / discriminant[0] == _Fraction(decode(n), decode(d))
        for value, (n, d) in zip(discriminant, expected, strict=True)
    ):
        return False

    e, d, c, b, a = [value / discriminant[0] for value in discriminant]
    invariant = c * c - 3 * b * d + 12 * a * e
    cubic = (
        72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c * c * c
    )
    disc = (4 * invariant * invariant * invariant - cubic * cubic) / _Fraction(
        RING.constant(27)
    )
    j = 256 * invariant * invariant * invariant / disc

    def product(block):
        scalar, powers = block
        result = RING.constant(fmpq(scalar))
        for terms, power in powers:
            result *= decode(terms) ** power
        return result

    def factored(name):
        encoding = data[name]
        return _Fraction(
            product(encoding["numerator_factors"]),
            product(encoding["denominator_factors"]),
        )

    delta = X + Y
    numerator = Y * (delta - 1) ** 2
    denominator = (delta**2 + delta - 2 * Y) ** 2
    complement = (delta**2 - Y) * ((delta + 1) ** 2 - 4 * Y)
    legendre = _Fraction(
        256 * (denominator**2 - numerator * denominator + numerator**2) ** 3,
        numerator**2 * complement**2 * denominator**2,
    )
    return (
        denominator - numerator == complement
        and disc == factored("discriminant")
        and j == factored("j")
        and j == legendre
    )


def verify_native_quartic(series):
    """Pull the invariant quartic back to the native chart (1,b,c,p)."""
    lax, half = _supports()
    index = len(lax) + half.index((0, 0))
    values = [_Fraction(v[index], den) for v, den in series]
    result = _curve_from_jet(
        values, _Fraction(THREE.constant(1)), _Fraction(THREE.constant(0))
    )

    def pull(terms):
        return THREE.from_dict({(i, i, j): (-1) ** i * fmpq(v) for i, j, v in terms})

    expected = certificate("complex_core_quartic")["normalized_g_coefficients"]
    return all(
        z / result[0] == _Fraction(pull(n), pull(d))
        for z, (n, d) in zip(result, expected, strict=True)
    )
