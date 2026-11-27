"""Column-vector convention, most significant bit first; site indices start at 0."""

from functools import lru_cache
import sympy as sp

PARAMETERS = sp.symbols("a b c d")
FIXED = tuple(map(sp.Rational, ("1/7", "1/2", "1/8", "3/11")))


def rotation(s):
    s = sp.sympify(s)
    return tuple(x / (1 + s**2) for x in (1 - s**2, -2 * s, 2 * s, 1 - s**2))


def reflection(s):
    a, _, c, _ = rotation(s)
    return a, c, c, -a


def stochastic(beta, gamma):
    return 1 - gamma, beta, gamma, 1 - beta


def face(params):
    a, b, c, d = params
    entries = {(0, 0): a, (0, 2): b, (2, 0): c, (2, 2): d}
    for col in (1, 3, 4, 5, 6, 7):
        entries[col ^ 2, col] = 1
    return sp.SparseMatrix(8, 8, entries)


def gate(n, center, params):
    """Update one target, including the repeated control on the two-site ring."""
    left = 1 << (n - 1 - (center - 1) % n)
    right = 1 << (n - 1 - (center + 1) % n)
    target = 1 << (n - 1 - center)
    a, b, c, d = params
    entries = {}
    for col in range(1 << n):
        if col & (left | right):
            entries[col ^ target, col] = 1
        else:
            entries[col & ~target, col] = b if col & target else a
            entries[col | target, col] = d if col & target else c
    return sp.SparseMatrix(1 << n, 1 << n, entries)


def layer(n, parity, params):
    if n < 2 or n % 2 or parity not in (0, 1):
        raise ValueError("A layer needs a positive even length and parity 0 or 1")
    result = sp.SparseMatrix.eye(1 << n)
    for center in range(parity, n, 2):
        result = gate(n, center, params) * result
    return result


def floquet(n, params):
    """U_even U_odd in the paper's one-based site labels."""
    return layer(n, 1, params) * layer(n, 0, params)


@lru_cache(maxsize=128)
def _embed_map(n, width, start):
    if not 1 <= width <= n:
        raise ValueError("A local density needs distinct physical sites")
    sites = tuple((start + k) % n for k in range(width))
    outside = tuple(j for j in range(n) if j not in sites)

    def scatter(value, positions):
        return sum(
            ((value >> k) & 1) << (n - j - 1) for k, j in enumerate(reversed(positions))
        )

    return (
        tuple(scatter(i, sites) for i in range(1 << width)),
        tuple(scatter(i, outside) for i in range(1 << (n - width))),
    )


def embed(operator, n, start):
    width = operator.rows.bit_length() - 1
    if operator.cols != operator.rows or 1 << width != operator.rows:
        raise ValueError("Expected a square qubit operator")
    sites, outside = _embed_map(n, width, start % n)
    entries = {
        (sites[r] | k, sites[c] | k): v
        for (r, c), v in operator.todok().items()
        for k in outside
    }
    return sp.SparseMatrix(1 << n, 1 << n, entries)


def soliton_weight(word, n):
    bits = [(word >> j) & 1 for j in range(n)]
    return sum(
        x * bits[(i + 1) % n] + 2 * (1 - bits[i - 1]) * x * (1 - bits[(i + 1) % n])
        for i, x in enumerate(bits)
    )
