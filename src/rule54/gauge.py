"""Layer gauges and projective spectral invariants valid on periodic chains."""

import sympy as sp
from .model import soliton_weight


def phase_weight(word, n):
    """Odd/even occupations use the paper's one-based labels."""
    bits = [(word >> (n - 1 - i)) & 1 for i in range(n)]
    odd, even = bits[::2], bits[1::2]
    return sum(odd) - sum(even) - 2 * sum(a * b for a, b in zip(odd, even))


def gauges(params, z, phase=1):
    """z rescales pair creation; phase is a fourth root of unity."""
    z, phase = map(sp.sympify, (z, phase))
    if z == 0 or sp.simplify(phase**4 - 1) != 0:
        raise ValueError("The gauge requires z nonzero and phase^4=1")
    a, b, c, d = params
    return phase * a, b / z**2, c * z**2, d / phase


def diagonal(n, z, phase=1):
    z, phase = map(sp.sympify, (z, phase))
    return sp.SparseMatrix.diag(
        *(
            z ** soliton_weight(w, n) * phase ** phase_weight(w, n)
            for w in range(1 << n)
        )
    )


def projective_moments(a, b, c, d):
    """tr(U_N^k)/tr(U_N)^k for (N,k)=(2,2),(2,4),(4,3)."""
    a, b, c, d = map(sp.sympify, (a, b, c, d))
    k = b * c
    x, h, z = k / a**4, d / a**3, 1 / a**4
    return (
        1 + 4 * x,
        1 + 8 * x + 8 * h * x + 4 * x * x,
        1 + 6 * x * x + 12 * x * z + 3 * h**4,
    )


def recover_invariants(m22, m24, m43):
    m22, m24, m43 = map(sp.sympify, (m22, m24, m43))
    x = (m22 - 1) / 4
    h = (m24 - 1 - 8 * x - 4 * x * x) / (8 * x)
    z = (m43 - 1 - 6 * x * x - 3 * h**4) / (12 * x)
    return 1 / z, x / z, h


def flip_cycle_power(word, n):
    """Exponent of bc in the two-period return weight when a=d=0."""
    if n < 2 or n % 2 or not 0 <= word < 1 << n:
        raise ValueError("Expected an even ring and one of its binary words")
    bits = [(word >> j) & 1 for j in range(n)]
    return sum(bits[j] == bits[(j + 2) % n] for j in range(n)) // 2
