"""Exact Krylov certificates for the nine-cell period, resolved by current and momentum."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
from flint import nmod_poly
import numpy as np
from scipy.sparse import csr_matrix
from .charges import certificate, density
from .model import rotation
from .short_rings import current


def _geometry(n):
    locations, sectors = {}, defaultdict(list)
    for word in range(1 << n):
        if word in locations:
            continue
        cycle = [word]
        following = (word % 4) << (n - 2) | (word >> 2)
        while following != word:
            cycle.append(following)
            following = (following % 4) << (n - 2) | (following >> 2)
        for i, state in enumerate(cycle):
            locations[state] = word, i
        sectors[current(word, n)].append((word, len(cycle)))
    return locations, sectors


def _half_column(word, n, face, p):
    a, b, c, d = face
    states = {word: 1}
    for center in range(0, n, 2):
        target = 1 << (n - 1 - center)
        adjacent = (1 << (n - 1 - (center - 1) % n)) | (1 << (n - 1 - (center + 1) % n))
        new = {}
        for x, value in states.items():
            if x & adjacent:
                new[x ^ target] = value
            elif x & target:
                new[x ^ target], new[x] = value * b % p, value * d % p
            else:
                new[x], new[x ^ target] = value * a % p, value * c % p
        states = new
    return {(x >> 1) | ((x & 1) << (n - 1)): value for x, value in states.items()}


@lru_cache(maxsize=1)
def _columns(n, prime, specialization, half_only=False):
    locations, sectors = _geometry(n)
    if isinstance(specialization, tuple):
        from sympy import Rational

        face = tuple(map(Rational, specialization))
    else:
        face = rotation(specialization)

    def residue(x):
        x = Fraction(x)
        return x.numerator * pow(x.denominator, -1, prime) % prime

    physical = tuple(map(residue, face))
    h = defaultdict(list)
    if not half_only:
        for (i, j), weight in density(face).todok().items():
            h[j].append((i, residue(weight)))
    mask, outside = (1 << n) - 1, n - 6
    columns = {}
    for sector in sectors.values():
        for word, _ in sector:
            half = _half_column(word, n, physical, prime)
            if half_only:
                columns[word] = [(*locations[y], v) for y, v in half.items() if v]
                continue
            row = defaultdict(int)
            for start in range(0, n, 2):
                rotated = ((word << start) | (word >> (n - start))) & mask
                for i, weight in h[rotated >> outside]:
                    output = (i << outside) | (rotated & ((1 << outside) - 1))
                    target = ((output >> start) | (output << (n - start))) & mask
                    row[target] += weight
            for target, value in half.items():
                row[target] += 7 * value
            columns[word] = [
                (*locations[y], v % prime) for y, v in row.items() if v % prime
            ]
    return sectors, columns


def _vectors(size, p, seed):
    mask = (1 << 64) - 1

    def numbers():
        state = seed
        while True:
            state = (state + 0x9E3779B97F4A7C15) & mask
            t = state
            t = ((t ^ (t >> 30)) * 0xBF58476D1CE4E5B9) & mask
            t = ((t ^ (t >> 27)) * 0x94D049BB133111EB) & mask
            yield (t ^ (t >> 31)) % p

    vals = np.fromiter(numbers(), dtype=np.int64, count=2 * size)
    return vals[::2].copy(), vals[1::2].copy()


def hankel_witness(sequence, n, p):
    """Nonzero iff the n by n moment Hankel matrix is nonsingular."""
    modulus = nmod_poly([0] * (2 * n - 1) + [1], p)
    remainder = nmod_poly(list(reversed(sequence[: 2 * n - 1])), p)
    while remainder.degree() >= n:
        modulus, remainder = remainder, modulus % remainder
    return int(remainder.leading_coefficient()) if remainder.degree() == n - 1 else 0


def _specialization(meta):
    return tuple(meta["parameters"]) if "parameters" in meta else meta["rotation_s"]


def sector_witness(meta, record):
    n, p = meta["spin_length"], meta["prime"]
    q, k, expected_size, seed = record[:4]
    sectors, columns = _columns(
        n, p, _specialization(meta), meta.get("half_only", False)
    )
    cells = n // 2
    words = [w for w, period in sectors[q] if k * period % cells == 0]
    if len(words) != expected_size:
        raise ValueError("Incorrect Fourier-sector dimension")
    size = len(words)
    if not size:
        return 0
    # Both the moment dot products and individual CSR rows fit signed int64.
    if size * (p - 1) ** 2 >= 2**63:
        raise ArithmeticError("An exact integer dot product could overflow")
    index = {w: j for j, w in enumerate(words)}
    root = meta["cell_root_of_unity"]
    powers = [pow(root, k * j, p) for j in range(cells)]
    rows, cols, values = [], [], []
    for j, word in enumerate(words):
        aggregated = defaultdict(int)
        for y, shift, value in columns[word]:
            if y in index:
                aggregated[index[y]] += powers[shift] * value
        for i, v in aggregated.items():
            if v % p:
                rows.append(i)
                cols.append(j)
                values.append(v % p)
    operator = csr_matrix((values, (rows, cols)), shape=(size, size), dtype=np.int64)
    vector, dual = _vectors(size, p, seed)
    seq = []
    for _ in range(2 * size - 1):
        seq.append(int(dual @ vector) % p)
        vector = (operator @ vector) % p
    return hankel_witness(seq, size, p)


def verify(workers=8, data=None):
    """Recompute every modular moment witness; no stochastic rank test is used."""
    from sympy import isprime

    if data is None:
        data = certificate("period18")
    p, root = data["prime"], data["cell_root_of_unity"]
    assert isprime(p) and pow(root, 9, p) == 1 and pow(root, 3, p) != 1
    half_only = data.get("half_only", False)
    geometry, _ = _columns(18, p, _specialization(data), half_only)
    expected = {
        (q, k): sum(1 for _, period in geometry[q] if k * period % 9 == 0)
        for q in geometry
        for k in range(9)
        if not half_only or k % 3
    }
    observed = {(q, k): n for q, k, n, _, _ in data["sectors"]}
    if (
        data["spin_length"] != 18
        or observed != expected
        or len(observed) != len(data["sectors"])
    ):
        return False
    with ThreadPoolExecutor(max_workers=workers) as pool:
        values = list(pool.map(lambda r: sector_witness(data, r), data["sectors"]))
    return (
        sum(r[2] for r in data["sectors"]) == (174720 if half_only else 2**18)
        and len({(r[0], r[1]) for r in data["sectors"]}) == len(data["sectors"])
        and all(v == r[4] and (v or not r[2]) for v, r in zip(values, data["sectors"]))
    )
