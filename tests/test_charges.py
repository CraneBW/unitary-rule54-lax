import pytest
import sympy as sp
from rule54.model import PARAMETERS, FIXED, rotation, stochastic, floquet, embed
from rule54.charges import (
    density,
    charge6,
    charge10,
    polynomial_density,
    apply_charge14,
)
from rule54.conservation import continuity_certificate, pad, difference
from rule54.jets import half_step_jet

Q = sp.Rational


def test_polynomial_continuity_all_four_parameters():
    k, current = continuity_certificate()
    assert (len(k), len(current)) == (1002, 156)
    assert k == difference(pad(current, 6, 0, 2), pad(current, 6, 2, 0), 0)


def test_all_four_parameter_half_step_third_jet():
    bs = half_step_jet(3)
    assert [len(b.entries) for b in bs[1:]] == [77, 80, 80]


@pytest.mark.parametrize(
    "n,p",
    [
        (6, FIXED),
        (8, FIXED),
        (10, rotation(Q(1, 2))),
        (6, rotation(Q(1, 3))),
        (8, rotation(Q(2, 3))),
        (6, stochastic(Q(1, 4), Q(1, 3))),
        (8, stochastic(Q(1, 2), Q(1, 5))),
        (6, (sp.I, Q(2), Q(3), -sp.I)),
    ],
)
def test_finite_q6(n, p):
    h, u = charge6(n, p), floquet(n, p)
    assert h * u == u * h


def test_adjacent_endpoint_densities_and_singular_stochastic_slice():
    h = density(PARAMETERS)
    assert all(((i ^ j) & 33) == 0 for i, j in h.todok())
    a, b, c, d = PARAMETERS
    p = stochastic(Q(1, 3), Q(2, 3))
    assert p[0] * p[3] - p[1] * p[2] == 0
    q = sum(
        (embed(polynomial_density(p), 6, i) for i in (0, 2, 4)),
        sp.SparseMatrix.zeros(64),
    )
    u = floquet(6, p)
    assert q * u == u * q
    assert (
        polynomial_density(FIXED)
        == density(FIXED) * (FIXED[0] * FIXED[3] - FIXED[1] * FIXED[2]) ** 3 / 16
    )


def test_charge_ten_complete_chain():
    p = rotation(Q(1, 2))
    u = floquet(10, p)
    h = charge10(10, p)
    assert h.nnz() and h * u == u * h


def test_charge_fourteen_on_two_columns():
    # At the undeformed point each gate is a permutation: apply one period to a
    # sparse column directly, independently of the local charge construction.
    n = 14
    p = rotation(0)

    def advance(word):
        for j in (*range(0, n, 2), *range(1, n, 2)):
            if word & ((1 << (n - 1 - (j + 1) % n)) | (1 << (n - 1 - (j - 1) % n))):
                word ^= 1 << (n - 1 - j)
        return word

    def period(v):
        return sp.SparseMatrix(
            1 << n, 1, {(advance(i), 0): z for (i, _), z in v.todok().items()}
        )

    vector = sp.SparseMatrix(1 << n, 1, {(0, 0): 2, (1169, 0): -3})
    h = apply_charge14(n, p, vector)
    assert h.nnz() and period(h) == apply_charge14(n, p, period(vector))


def test_higher_logarithmic_charge_from_continuous_tensor():
    from rule54.rotation_lax import lax_jet
    from rule54.transfer import logarithmic_charge

    s = Q(1, 2)
    jets = lax_jet(s, 3)
    u = floquet(6, rotation(s))
    assert logarithmic_charge(jets[:2], 3) == charge6(6, rotation(s))
    for k in (2, 3):
        q = logarithmic_charge(jets[: k + 1], 3)
        assert q.nnz() and q * u == u * q


def test_published_range_fourteen_is_the_connected_third_coefficient():
    from rule54.charges import source_lax_jet
    from rule54.transfer import apply_normalized_series

    jets = source_lax_jet(FIXED)
    n = 14
    v = sp.SparseMatrix(1 << n, 1, {(int("00110011001100", 2), 0): 1})

    def apply(order, column):
        return apply_normalized_series(jets[: order + 1], 7, column)[order]

    _, f1, f2, f3 = apply_normalized_series(jets, 7, v)
    expected = -3 * f3 + apply(1, f2) + 2 * apply(2, f1) - apply(1, apply(1, f1))
    assert apply_charge14(n, FIXED, v) == expected
