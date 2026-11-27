"""RLL at the two published elliptic points, using a biquadratic integer basis."""

from collections import defaultdict
from flint import fmpq, fmpq_poly, fmpz, nmod_mat
from .charges import certificate


def _linear_tensor(u, root_denominator):
    data = certificate("fixed_lax")
    linear = []
    common = fmpz(1)
    for p, q, d in data["formulas"]:
        divisor = fmpq_poly(d)(u)
        pair = fmpq_poly(p)(u) / divisor, fmpq_poly(q)(u) / (divisor * root_denominator)
        for value in pair:
            common = common.lcm(value.denominator)
        linear.append(pair)
    values = [
        tuple(x.numerator * (common // x.denominator) for x in pair) for pair in linear
    ]
    return {(i, j): values[k] for i, j, k in data["entries"]}


def _product_rows(left, right, left_has_first_root):
    rows = defaultdict(list)
    for (i, j), v in right.items():
        rows[i // 16].append((i % 16, j, v))
    output = defaultdict(dict)
    for (i, j), a in left.items():
        for tail, k, b in rows[j % 4]:
            x, y = (a, b) if left_has_first_root else (b, a)
            entry = x[0] * y[0], x[1] * y[0], x[0] * y[1], x[1] * y[1]
            dest = output[16 * i + tail]
            col = 64 * (j // 4) + k
            dest[col] = (
                tuple(v + w for v, w in zip(dest[col], entry)) if col in dest else entry
            )
    return output


def verify_fixed_pair():
    """Return full exact RLL residual test and determinant reduced at the witness."""
    data = certificate("fixed_r_pair")
    c, d = map(fmpz, data["radicands"])
    u, v = fmpq(1, 6), fmpq(2, 5)
    gpoly = fmpq_poly(certificate("fixed_lax")["g"])
    if 36 * gpoly(u) != c or 625 * gpoly(v) != d:
        raise ValueError("Spectral roots do not match the elliptic curve")
    lu, lv = _linear_tensor(u, 6), _linear_tensor(v, 25)
    left, right = _product_rows(lv, lu, False), _product_rows(lu, lv, True)
    common = fmpz(1)
    for *_, den in data["formulas"]:
        common = common.lcm(den)
    values = [
        tuple(fmpz(x) * (common // den) for x in coeff)
        for *coeff, den in data["formulas"]
    ]
    r = defaultdict(list)
    prime, rootc, rootd = (data["rank_witness"][k] for k in ("p", "sqrt_C", "sqrt_D"))
    if (rootc**2 - c) % prime or (rootd**2 - d) % prime:
        raise ValueError("Invalid residue-field embedding")
    witness = nmod_mat(256, 256, prime)
    for i, j, k in data["entries"]:
        r[i].append((j, values[k]))
        a, b, e, h, den = data["formulas"][k]
        witness[i, j] = (
            (a + b * rootc + e * rootd + h * rootc * rootd)
            * pow(den, -1, prime)
            % prime
        )

    def multiply(x, y):
        a, b, e, h = x
        p, q, t, z = y
        return (
            a * p + c * b * q + d * (e * t + c * h * z),
            a * q + b * p + d * (e * z + h * t),
            a * t + e * p + c * (b * z + h * q),
            a * z + b * t + e * q + h * p,
        )

    zero = (0, 0, 0, 0)
    for i in range(1024):
        head, tail = divmod(i, 256)
        row = {}
        for b, x in r[tail]:
            for j, y in left[256 * head + b].items():
                row[j] = tuple(v + w for v, w in zip(row.get(j, zero), multiply(x, y)))
        for k, y in right[i].items():
            first, last = divmod(k, 4)
            for b, x in r[first]:
                j = 4 * b + last
                row[j] = tuple(v - w for v, w in zip(row.get(j, zero), multiply(x, y)))
        if any(any(value) for value in row.values()):
            return False, int(witness.det())
    return True, int(witness.det())
