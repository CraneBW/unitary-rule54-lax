from functools import lru_cache

from flint import fmpq, fmpq_poly
import sympy as sp

from rule54.factorization import (
    Operation,
    compile_operation,
    endpoint_operations,
    verify_endpoint_balance,
)
from rule54.rotation_lax import tensors


def test_half_step_implies_endpoint_determinant_balance():
    assert verify_endpoint_balance()


def test_full_endpoint_factorization_of_the_rotation_tensor():
    lax = tensors(sp.Rational(1, 2), sp.Rational(1, 96))[0]
    blocks = [sp.SparseMatrix.eye(16) for _ in range(4)]
    ops = list(endpoint_operations(lax))
    assert len(ops) == 899
    for end, value, op in ops:
        for block, matrix in enumerate(blocks):
            if (block // 2 if end == 0 else block % 2) != value:
                continue
            i, j = op.i, op.j
            if op.kind == "scale":
                matrix[i, :] = op.weight * matrix[i, :]
            elif op.kind == "swap":
                matrix.row_swap(i, j)
            else:
                matrix[i, :] = matrix[i, :] + op.weight * matrix[j, :]
    for block, matrix in enumerate(blocks):
        ix = [32 * (block // 2) + 2 * i + block % 2 for i in range(16)]
        assert matrix == lax.extract(ix, ix)


def test_nearest_neighbor_gate_compiler_in_the_exact_cyclotomic_field():
    # A primitive sixteenth root is enough for all four-control X gates.
    z = sp.Symbol("z")
    modulus = fmpq_poly([1] + [0] * 7 + [1])
    one = fmpq_poly([1])
    zero = fmpq_poly()

    @lru_cache(None)
    def field(v):
        v = v.xreplace({sp.I: z**4}).replace(
            lambda term: term.is_Pow and term.base == -1,
            lambda term: z ** int(8 * term.exp),
        )
        p = sp.Poly(v, z)
        return (
            fmpq_poly([fmpq(int(k.p), int(k.q)) for k in reversed(p.all_coeffs())])
            % modulus
        )

    for endpoint, flag, op in [
        (0, 1, Operation("shear", 2, 5, sp.Rational(3, 7))),
        (5, 0, Operation("scale", 3, 3, 2**16)),
        (0, 0, Operation("swap", 3, 9)),
    ]:
        col = {(i, i): one for i in range(64)}
        for start, matrix in compile_operation(endpoint, flag, op):
            shift = 3 - start
            assert 0 <= start <= 3
            steps = [[] for _ in range(8)]
            for (i, j), v in matrix.todok().items():
                assert not (i ^ j) & 5
                steps[j].append((i, field(v)))
            new = {}
            for (row, input_word), val in col.items():
                block = (row >> shift) & 7
                for i, v in steps[block]:
                    key = (row ^ ((i ^ block) << shift), input_word)
                    new[key] = new.get(key, zero) + (v * val) % modulus
            col = {k: v for k, v in new.items() if v}
        wanted = {}
        for word in range(64):
            end = (word >> (5 - endpoint)) & 1
            data = (word >> 1) & 15
            others = word & 33
            index = word
            coeff = one
            if end == flag:
                if op.kind == "scale" and data == op.i:
                    coeff = field(sp.sympify(op.weight))
                elif op.kind == "swap" and data in (op.i, op.j):
                    index = others | ((op.i ^ op.j ^ data) << 1)
                elif op.kind == "shear" and data == op.j:
                    wanted[others | (op.i << 1), word] = field(op.weight)
            wanted[index, word] = coeff
        assert col == wanted
