from fractions import Fraction
import sympy as sp
from rule54.charges import certificate
from rule54.complex_core import (
    core_curve_value,
    dressed_complex_transfer,
    verify_core_half,
    verify_core_regularity,
)
from rule54.physical_dressing import (
    complex_a,
    complex_lax,
    complex_r,
    verify_charge_dressing,
    verify_time_weights,
)
from rule54.hard_support import verify_hard_support
from rule54.model import embed, face, floquet
from rule54.transfer import transfer, uncheck


def test_all_generic_elliptic_core_coefficients():
    assert verify_core_regularity()
    assert verify_core_half()


def test_exact_virtual_subspaces_and_gauge_transport():
    assert verify_hard_support() == (True, 49)
    assert verify_charge_dressing() == (True, 192, 24)
    assert verify_time_weights() == (True, 25)


def test_primitive_half_period_witnesses_and_five_cell_bound():
    from rule54.cyclic18 import verify

    data = certificate("primitive_period")
    for witness in data["witnesses"].values():
        assert verify(data=witness)
    bounds = data["pauli_locality"]
    n, d, r, g = (bounds[k] for k in ("cells", "cell_dimension", "window", "cycles"))
    assert (
        n * (d * d) ** (r - g)
        == bounds["maximum_local_strings_per_orbit_class"]
        == 2304
    )
    assert d ** (n - g) == bounds["coefficient_abs_denominator"] == 4096
    assert Fraction(2304, 4096) == Fraction(9, 16) < 1


def test_generic_local_lax_and_both_dressed_intertwiners():
    from flint import fmpq
    from rule54.r_matrix import _join, determinant_witness, verify_rll
    from rule54.curve import tangent_point

    f = tuple(map(sp.Rational, (2, 4, "-5/4", "17/2")))
    w = sp.Symbol("w")
    g = sp.Poly(core_curve_value(5, 17, w), w)
    u, y = tangent_point([g.nth(j) for j in range(5)], 1)
    g1 = sp.Poly(g.as_expr().subs(w, w + u), w)
    shift, y2 = tangent_point([g1.nth(j) for j in range(5)], y)
    v = u + shift
    lu, lv = complex_lax(f, u, y), complex_lax(f, v, y2)
    for n in (6, 8):
        row = transfer(uncheck(lu), 4, n // 2)
        assert row == dressed_complex_transfer(n, f, u, y)
        evolution = floquet(n, f)
        assert row * evolution == evolution * row
        if n == 6:
            second = transfer(uncheck(lv), 4, n // 2)
            assert row * second == second * row
    a = complex_a(f, u, y)
    gate = face(f)
    k = embed(gate, 4, 0) * embed(gate, 4, 1)
    assert embed(a, 8, 2) * embed(lu, 8, 0) * embed(k, 8, 4) == embed(k, 8, 0) * embed(
        lu, 8, 2
    ) * embed(a, 8, 0)
    exchange = complex_r(f, v, u, y2, y)

    def rational(matrix):
        return {k: fmpq(int(r.p), int(r.q)) for k, r in matrix.todok().items()}

    local, m = rational(lu), rational(lv)
    assert verify_rll(_join(m, local), _join(local, m), rational(exchange))
    assert determinant_witness(exchange, 1000003) == 249659
