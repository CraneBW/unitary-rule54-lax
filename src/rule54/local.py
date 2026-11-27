"""Sparse exact products in Q[u,y]/(y²-G); denominators are cleared per operator."""

from collections import defaultdict
from functools import lru_cache
from flint import fmpq, fmpq_poly
from .charges import certificate
from .model import FIXED, face
from .conservation import pad

P = fmpq_poly
G = P(certificate("fixed_lax")["g"])


@lru_cache(maxsize=None)
def cleared_tensor(name):
    """Return a matrix over the coordinate ring and its nonzero common denominator."""
    return clear_quadratic(certificate(name))


def clear_quadratic(data):
    triples = [tuple(P(c) for c in entry) for entry in data["formulas"]]
    denominator = P([1])
    for _, _, c in triples:
        denominator *= c // denominator.gcd(c)
        denominator /= denominator.leading_coefficient()
    coeffs = [(a * (denominator // c), b * (denominator // c)) for a, b, c in triples]
    return {(i, j): coeffs[k] for i, j, k in data["entries"]}, denominator


def fixed_gate():
    return {
        ij: (P([fmpq(int(v.p), int(v.q))]), P())
        for ij, v in face(FIXED).todok().items()
    }


def multiply(a, b, curve=G):
    by_row = defaultdict(list)
    for (k, j), val in b.items():
        by_row[k].append((j, val))
    out = {}
    for (i, k), (x, y) in a.items():
        for j, (z, w) in by_row[k]:
            const = x * z
            if y and w:
                const += curve * y * w
            linear = x * w + y * z
            key = i, j
            if key in out:
                c, linear_part = out[key]
                const += c
                linear += linear_part
            if const or linear:
                out[key] = const, linear
            else:
                out.pop(key, None)
    return out


def verify_fixed_intertwiners():
    """Check every entry of the 128² half-step and 256² full-step equations."""
    lax, _ = cleared_tensor("fixed_lax")
    b, _ = cleared_tensor("fixed_b")
    a, _ = cleared_tensor("fixed_a")
    gate = fixed_gate()
    step = multiply(pad(gate, 3, 0, 1), pad(gate, 3, 1, 0))
    half_left = multiply(
        pad(b, 5, 2, 0), multiply(pad(lax, 6, 0, 1), pad(gate, 3, 4, 0))
    )
    half_right = multiply(
        multiply(pad(gate, 3, 0, 4), pad(lax, 6, 1, 0)), pad(b, 5, 0, 2)
    )
    full_left = multiply(
        pad(a, 6, 2, 0), multiply(pad(lax, 6, 0, 2), pad(step, 4, 4, 0))
    )
    full_right = multiply(
        multiply(pad(step, 4, 0, 4), pad(lax, 6, 2, 0)), pad(a, 6, 0, 2)
    )
    return half_left == half_right, full_left == full_right


def residue_matrix(name, dimension, prime, u, y):
    """A defined specialization in F_p. Nonzero determinant witnesses generic rank."""
    from flint import nmod_mat

    data = certificate(name)

    def evaluate(coeffs):
        value = 0
        for c in reversed(coeffs):
            value = (value * u + c) % prime
        return value

    if (y * y - evaluate(certificate("fixed_lax")["g"])) % prime:
        raise ValueError("The residue point is off the curve")
    vals = [
        ((evaluate(a) + y * evaluate(b)) * pow(evaluate(c), -1, prime)) % prime
        for a, b, c in data["formulas"]
    ]
    result = nmod_mat(dimension, dimension, prime)
    for i, j, k in data["entries"]:
        result[i, j] = vals[k]
    return result
