"""Weighted deterministic cycles on the triangular faces b*c=0."""

from collections import Counter


def _bits(word, n):
    if n < 2 or n % 2 or not 0 <= word < 1 << n:
        raise ValueError("Expected a binary word on a positive even ring")
    return [(word >> (n - 1 - j)) & 1 for j in range(n)]


def diagonal_step(word, n):
    """One RCA54 period and the exponents of a and d in its amplitude."""
    bits = _bits(word, n)
    a_count = d_count = 0
    for parity in (0, 1):
        for j in range(parity, n, 2):
            if bits[j - 1] or bits[(j + 1) % n]:
                bits[j] ^= 1
            elif bits[j]:
                d_count += 1
            else:
                a_count += 1
    result = 0
    for bit in bits:
        result = 2 * result + bit
    return result, a_count, d_count


def potential(word, n, parity=0):
    """Local potential for the rescaling (a,d) -> (a/t,d*t^9)."""
    bits = _bits(word, n)
    if parity not in (0, 1):
        raise ValueError("The active parity is zero or one")
    value = sum(bit * bits[(j + 1) % n] for j, bit in enumerate(bits))
    for j, bit in enumerate(bits):
        if j % 2 == parity:
            value -= bit
        else:
            isolated = bit * (1 - bits[j - 1]) * (1 - bits[(j + 1) % n])
            value += bit + 4 * isolated
    return value


def trace_monomials(n, power):
    """Coefficients {(i,j): k} of tr(U_N^power) on either triangular face."""
    if power < 1:
        raise ValueError("Use a positive trace power")
    seen = set()
    result = Counter()
    for word in range(1 << n):
        if word in seen:
            continue
        a_count = d_count = length = 0
        current = word
        while current not in seen:
            seen.add(current)
            current, a, d = diagonal_step(current, n)
            a_count += a
            d_count += d
            length += 1
        if power % length == 0:
            factor = power // length
            result[factor * a_count, factor * d_count] += length
    return dict(result)


def diagonal_grade_separation(n):
    """Group deterministic cycles by wall current and slope (A-D)/length."""
    from fractions import Fraction
    from .model import soliton_weight
    from .short_rings import current

    seen = set()
    sectors = {}
    for word in range(1 << n):
        if word in seen:
            continue
        target = word
        length = exponent = 0
        while target not in seen:
            seen.add(target)
            target, a_count, d_count = diagonal_step(target, n)
            exponent += a_count - d_count
            length += 1
        key = current(word, n), Fraction(exponent, length)
        sectors.setdefault(key, set()).add(soliton_weight(word, n))
    return sectors


def diagonal_transfer(n, a, d, root, w):
    """Conserved dressed transfer at F=diag(a,d), with a fixed root^8=a*d."""
    import sympy as sp
    from .determinant_slices import tensors
    from .transfer import transfer, uncheck

    a, d, root = map(sp.sympify, (a, d, root))
    if root == 0 or sp.cancel(root**8 - a * d) != 0:
        raise ValueError("Expected nonzero root with root^8=a*d")
    alpha = a * root
    lax, _ = tensors((alpha, 0, 0, 1 / alpha), w)
    row = transfer(uncheck(lax), 4, n // 2)
    weights = [potential(i, n) for i in range(1 << n)]
    return sp.SparseMatrix(
        1 << n,
        1 << n,
        {
            (i, j): value * root ** (weights[i] - weights[j])
            for (i, j), value in row.todok().items()
        },
    )
