"""An auxiliary-space determinant formula normalized at the frozen word (0,3,0,3)."""

from collections import defaultdict
import sympy as sp


def boundary_matrix(top, bottom, word=51):
    """W(top,bottom), with four input cells free and four output cells fixed.

    The integer 51 is the base-four word (0,3,0,3). The final two virtual
    states index the row and the free physical input word indexes the column.
    """

    def letters(tensor):
        out = defaultdict(list)
        for (r, c), v in tensor.todok().items():
            out[c // 4, c % 4].append((r % 16, r // 16, v))
        return out

    high, low = letters(top), letters(bottom)
    states = {(word, 0): sp.S.One}
    for shift in (6, 4, 2, 0):
        physical = (word >> shift) % 4
        nxt = defaultdict(int)
        for (aux, source), weight in states.items():
            a, b = divmod(aux, 16)
            for i in range(4):
                for bb, j, x in low[b, i]:
                    for aa, o, y in high[a, j]:
                        if o == physical:
                            nxt[16 * aa + bb, 4 * source + i] += weight * x * y
        states = nxt
    return sp.SparseMatrix(256, 256, states)


def determinantal_r(lu, lv):
    """W(u,v) W(v,u)^-1 for checked tensors, on its regular determinant chart."""
    left, right = boundary_matrix(lu, lv), boundary_matrix(lv, lu)
    left_entries, right_entries = left.todok(), right.todok()
    if not all(
        x.is_Rational for rows in (left_entries, right_entries) for x in rows.values()
    ):
        # Expanding a generic 256 by 256 adjugate obscures the closed formula.
        # Keep the product evaluable after a parameter specialization.
        return sp.MatMul(
            left.as_immutable(), sp.Inverse(right.as_immutable()), evaluate=False
        )
    from flint import fmpq, fmpq_mat

    neighbors = {i: set() for i in range(256)}
    for i, j in left_entries.keys() | right_entries.keys():
        neighbors[i].add(j)
        neighbors[j].add(i)
    unseen = set(neighbors)
    output = {}

    def block(entries, indices):
        m = fmpq_mat(len(indices), len(indices))
        for i, row in enumerate(indices):
            for j, column in enumerate(indices):
                v = entries.get((row, column))
                if v is not None:
                    m[j, i] = fmpq(int(v.p), int(v.q))
        return m

    while unseen:
        root = unseen.pop()
        component = [root]
        for i in component:
            new = neighbors[i] & unseen
            unseen -= new
            component.extend(new)
        indices = sorted(component)
        r = block(right_entries, indices).solve(block(left_entries, indices))
        for i, row in enumerate(indices):
            for j, column in enumerate(indices):
                v = r[j, i]
                if v:
                    output[row, column] = sp.Rational(
                        int(v.numerator), int(v.denominator)
                    )
    return sp.SparseMatrix(256, 256, output)


def forced_vacuum(positions):
    """Possible outgoing auxiliary states of the four-letter rank-one word."""
    letters = defaultdict(list)
    for r, c in positions:
        letters[c // 4, c % 4].append(divmod(r, 16))
    states = {(a, b) for a in range(16) for b in range(16)}
    for output, incoming in ((2, 0), (1, 3), (2, 0), (1, 3)):
        states = {
            (a1, b1)
            for a, b in states
            for middle, b1 in letters[b, incoming]
            for o, a1 in letters[a, middle]
            if o == output
        }
    return states


def rotation_r(s, v, u):
    """The checked exchange R(v,u) in the four-cell boundary normalization."""
    from .rotation_lax import tensors

    lu, _ = tensors(s, u)
    lv, _ = tensors(s, v)
    return determinantal_r(lu, lv)
