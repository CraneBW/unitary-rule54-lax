"""Finite-word cyclicity test for three fused auxiliary representations."""

from collections import defaultdict
from flint import nmod_mat


def vacuum_determinant(matrices, prime):
    """Determinant of the 4096 six-letter words from the virtual state (3,3,3).

    The outgoing physical word is fixed to 0,3,0,3,0,3. A nonzero determinant
    after specialization certifies characteristic-zero cyclicity.
    """

    def letters(matrix):
        blocks = defaultdict(list)
        for (r, c), q in matrix.todok().items():
            v = int(q.p) * pow(int(q.q), -1, prime) % prime
            blocks[c // 4, c % 4].append((r % 16, r // 16, v))
        return blocks

    high, middle, low = map(letters, matrices)
    moves = defaultdict(list)
    for old in range(4096):
        a, b, c = old // 256, old // 16 % 16, old % 16
        for inp in range(4):
            weights = defaultdict(int)
            for cc, j, v in low[c, inp]:
                for bb, i, w in middle[b, j]:
                    for aa, out, t in high[a, i]:
                        if out in (0, 3):
                            weights[out, 256 * aa + 16 * bb + cc] += v * w * t
            for (out, new), val in weights.items():
                if val % prime:
                    moves[old, out].append((new, inp, val % prime))
    rows = {819: {0: 1}}
    for out in (0, 3) * 3:
        nxt = defaultdict(dict)
        for old, row in rows.items():
            for new, inp, v in moves[old, out]:
                nr = nxt[new]
                for j, x in row.items():
                    k = 4 * j + inp
                    nr[k] = nr.get(k, 0) + v * x
        rows = {
            i: {j: y for j, x in row.items() if (y := x % prime)}
            for i, row in nxt.items()
        }
    # A simultaneous permutation by connected components is a block diagonalization.
    parent = list(range(4096))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, row in rows.items():
        for j in row:
            a, b = root(i), root(j)
            if a != b:
                parent[a] = b
    blocks = defaultdict(list)
    for j in range(4096):
        blocks[root(j)].append(j)
    det = 1
    for indices in blocks.values():
        block = nmod_mat(
            [[rows.get(i, {}).get(j, 0) for j in indices] for i in indices], prime
        )
        det = det * int(block.det()) % prime
    return det
