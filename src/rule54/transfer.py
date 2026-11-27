"""Periodic transfer matrix by tracing virtual matrix products in physical order."""

from collections import defaultdict
import sympy as sp


def transfer(operator, physical_dim, length):
    """Unchecked tensor ordering (virtual, physical) at both ends."""
    if length < 1:
        raise ValueError("A periodic row must contain at least one cell")
    virtual = operator.rows // physical_dim
    if operator.shape != (virtual * physical_dim,) * 2:
        raise ValueError("Incompatible physical dimension")
    transitions = defaultdict(list)
    for (r, c), v in operator.todok().items():
        a_out, output = divmod(r, physical_dim)
        a_in, source = divmod(c, physical_dim)
        transitions[a_in].append((a_out, output, source, v))
    entries = defaultdict(int)
    for left in range(virtual):
        states = {(left, 0, 0): sp.S.One}
        for _ in range(length):
            new = defaultdict(int)
            for (a, output, source), amp in states.items():
                for b, s, t, v in transitions[a]:
                    new[b, output * physical_dim + s, source * physical_dim + t] += (
                        amp * v
                    )
            states = new
        for (a, output, source), v in states.items():
            if a == left:
                entries[output, source] += v
    return sp.SparseMatrix(physical_dim**length, physical_dim**length, entries)


def uncheck(operator, physical_dim=4, auxiliary_qubits=4):
    """Move the checked output's oldest physical_dim digit to the right end."""
    virt = 1 << auxiliary_qubits
    if operator.shape != (virt * physical_dim,) * 2:
        raise ValueError("Unexpected checked tensor dimensions")
    return sp.SparseMatrix(
        operator.rows,
        operator.cols,
        {
            ((r % virt) * physical_dim + r // virt, c): v
            for (r, c), v in operator.todok().items()
        },
    )


def shift_cells(length, distance=1, dim=4):
    n = dim**length
    d = dim ** (distance % length)
    return sp.SparseMatrix(
        n, n, {((i % d) * (n // d) + i // d, i): 1 for i in range(n)}
    )


def transfer_series(checked, length):
    """Taylor coefficients of the periodic transfer row through len(checked)-1."""
    if not checked or length < 1:
        raise ValueError("A finite jet and at least one cell are required")
    highest = len(checked) - 1
    transitions = defaultdict(list)
    for degree, op in enumerate(checked):
        m = uncheck(op)
        for (r, c), weight in m.todok().items():
            transitions[c // 4].append((degree, r // 4, r % 4, c % 4, weight))
    coefficients = [defaultdict(int) for _ in checked]
    for left in range(16):
        states = {(left, 0, 0, 0): sp.S.One}
        for _ in range(length):
            updated = defaultdict(int)
            for (aux, row, col, order), value in states.items():
                for k, new, i, j, weight in transitions[aux]:
                    if order + k <= highest:
                        updated[new, 4 * row + i, 4 * col + j, order + k] += (
                            value * weight
                        )
            states = updated
        for (aux, row, col, order), value in states.items():
            if aux == left:
                coefficients[order][row, col] += value
    size = 4**length
    return [sp.SparseMatrix(size, size, block) for block in coefficients]


def logarithmic_charge(checked, length):
    """k! [w^k] log(S^-2 t(w)), using a checked local jet of order k."""
    from math import factorial

    order = len(checked) - 1
    if order < 1:
        raise ValueError("Supply a local jet of positive order")
    row = transfer_series(checked, length)
    shift = shift_cells(length, -2)
    if shift * row[0] != sp.eye(4**length):
        raise ValueError("The transfer row is not regular")
    f = [None] + [shift * op for op in row[1:]]
    power = f.copy()
    result = power[order]
    for k in range(2, order + 1):
        prev = power
        power = [None] * (order + 1)
        for degree in range(k, order + 1):
            terms = [prev[j] * f[degree - j] for j in range(k - 1, degree)]
            power[degree] = sum(terms[1:], terms[0])
        result += sp.Rational((-1) ** (k + 1), k) * power[order]
    return result * factorial(order)


def apply_normalized_series(checked, length, vector):
    """Apply all coefficients of S^-2 t to a sparse column without constructing t."""
    size = 4**length
    if vector.shape != (size, 1):
        raise ValueError("Incompatible physical column")
    transitions = defaultdict(list)
    for k, op in enumerate(checked):
        for (r, c), weight in uncheck(op).todok().items():
            transitions[c // 4, c % 4].append((k, r // 4, r % 4, weight))
    output = [defaultdict(int) for _ in checked]
    divisor = 4 ** (2 % length)
    for (word, _), amplitude in vector.todok().items():
        for left in range(16):
            states = {(left, 0, 0): amplitude}
            for i in reversed(range(length)):
                digit = word >> (2 * i) & 3
                new = defaultdict(int)
                for (aux, row, k), value in states.items():
                    for m, b, y, v in transitions[aux, digit]:
                        if k + m < len(checked):
                            new[b, 4 * row + y, k + m] += value * v
                states = new
            for (aux, row, k), v in states.items():
                if aux == left:
                    pos = (row % (size // divisor)) * divisor + row // (size // divisor)
                    output[k][pos, 0] += v
    return [sp.SparseMatrix(size, 1, entries) for entries in output]


def current_grading(positions):
    """Check the auxiliary charge balance on the entire checked L support."""
    grades = (0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, -1, -1, -1, 0, -1)
    for row, column in positions:
        old, incoming = divmod(column, 4)
        outgoing, new = divmod(row, 16)
        o, e = divmod(incoming, 2)
        ro, re = divmod(outgoing, 2)
        if (ro, new % 2) != (old // 8, e):
            return False
        if grades[new] - grades[old] != re * (ro - new // 8) - o * (e - old % 2):
            return False
    return True
