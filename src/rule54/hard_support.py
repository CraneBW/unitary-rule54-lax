"""Small quadratic-field minors certifying the virtual basis for physical dressing."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations
from .complex_core import _weights, _radicand, _ZERO, _ONE
from .deformation_lift import _weights as lift_weights
from .physical_dressing import _sector


def _minors():
    data, _ = _weights()
    positions = {(i, j) for i, j, *_ in data["L"]}
    grades = lift_weights("L")
    for r, c in positions:
        if r >> 5 != c >> 5 or (r - c) % 2 or (r >> 5 and ((r ^ c) & 16)):
            raise ValueError("The elementary endpoint constraints must already hold")
    for i in (1, 3):
        by_group = defaultdict(list)
        for p in range(4):
            by_group[_sector(4 * p + i)].append(p)
        for sector, sources in by_group.items():
            pivots = [4 * p + i for p in sources]
            others = [j for j in range(16) if _sector(j) == sector and j not in pivots]
            for o in range(4):
                for old in range(16):
                    columns = [(0, 4 * p + i) for p in sources] + [
                        (16 * o, 4 * old + i)
                    ]
                    if len(set(columns)) < len(columns):
                        continue
                    for extra in others:
                        rows = pivots + [extra]
                        terms = Counter()
                        for perm in permutations(range(len(rows))):
                            coordinates = tuple(
                                sorted(
                                    (columns[k][0] + rows[j], columns[k][1])
                                    for j, k in enumerate(perm)
                                )
                            )
                            if all(key in positions for key in coordinates):
                                inversions = sum(
                                    a > b
                                    for j, a in enumerate(perm)
                                    for b in perm[j + 1 :]
                                )
                                terms[coordinates] += (-1) ** inversions
                        terms = {k: v for k, v in terms.items() if v}
                        if terms:
                            degree = {sum(grades[ij] for ij in term) for term in terms}
                            if len(degree) != 1:
                                raise ArithmeticError(
                                    "The projected minor must be homogeneous in the diagonal lift"
                                )
                            yield tuple(sorted(terms.items()))


def verify_hard_support():
    data, polys = _weights()
    weights = {(i, j): (a, b, d) for i, j, a, b, d in data["L"]}
    g = _radicand()

    @lru_cache(maxsize=512)
    def product(term):
        a, b, d = _ONE, _ZERO, _ONE
        for index in term:
            x, y, z = weights[index]
            a, b = a * polys[x] + g * b * polys[y], a * polys[y] + b * polys[x]
            d = d * polys[z]
        return a, b, d

    seen = set(_minors())
    for determinant in seen:
        entries = [(*product(term), sign) for term, sign in determinant]
        den = _ONE
        for _, _, d, _ in entries:
            den *= d // den.gcd(d)
        a, b = _ZERO, _ZERO
        for x, y, d, s in entries:
            factor = (den // d) * s
            a += factor * x
            b += factor * y
        if a or b:
            return False, len(seen)
    return True, len(seen)


def verify_negative_hard_support():
    from math import prod
    from .rotation_lax import cleared_tensor

    lax, _ = cleared_tensor("L", "det_minus_core")
    return all(
        not sum(sign * prod(lax[ij] for ij in term) for term, sign in minor)
        for minor in set(_minors())
    )
