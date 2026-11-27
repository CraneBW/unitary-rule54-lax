"""Cyclicity witnesses for commuting transfers on short periodic rings."""

from flint import nmod_mat
from .model import layer
from .transfer import shift_cells


def current(word, n):
    """The alternating domain-wall count, equal to minus half the Pauli current."""
    bits = [(word >> (n - 1 - j)) & 1 for j in range(n)]
    return sum((-1) ** j * (bits[j] != bits[(j + 1) % n]) for j in range(n))


def resultant(params, n, prime=2521):
    """Modular resultant of char(Z) and its derivative, Z=half+7S+23J_wall."""
    one_spin = shift_cells(n, dim=2)
    half = one_spin * layer(n, 0, params)
    size = 1 << n
    matrix = nmod_mat(size, size, prime)
    for i in range(size):
        matrix[i, i] = 23 * current(i, n) % prime
    for operator, multiplier in ((one_spin**2, 7), (half, 1)):
        for (i, j), q in operator.todok().items():
            z = int(q.p) * pow(int(q.q), -1, prime)
            matrix[i, j] = (int(matrix[i, j]) + multiplier * z) % prime
    f = matrix.charpoly()
    return int(f.resultant(f.derivative()))
