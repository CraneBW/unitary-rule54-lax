import pytest
import sympy as sp
from rule54.charges import certificate, density
from rule54.curve import (
    fixed_curve,
    fixed_lax,
    fixed_lax_jet,
    fixed_b_jet,
    quartic_invariants,
)
from rule54.fixed_pair import verify_fixed_pair
from rule54.local import verify_fixed_intertwiners, residue_matrix
from rule54.model import FIXED, face, rotation, embed, floquet
from rule54.r_matrix import rotation_pair, determinant_witness, yang_baxter_sample
from rule54.rotation_lax import (
    chart,
    tensors,
    intertwiner_a,
    spectral_coordinate,
    rotation_curve,
    spectral_y,
    uniformizer,
    verify_half_step,
    verify_regular_jet,
)
from rule54.transfer import transfer, uncheck

Q = sp.Rational


def test_elliptic_invariants_and_uniformization():
    data = certificate("fixed_curve")
    u, h = sp.symbols("u h")
    g = fixed_curve(u)
    assert sp.discriminant(g, u) == int(data["discriminant"])
    i, j, disc, m = quartic_invariants(data["ascending"])
    assert (i, j, m) == (int(data["I"]), int(data["J"]), Q(data["j"]))
    assert disc == sp.prod(int(k) ** v for k, v in data["factorization"].items())
    w = 4986289 - 812950446 * u + 159671231430 * u * u
    assert sp.expand(g - w * w + 2128701678157824 * u * u * (2739 * u - 29) ** 2) == 0
    # Translate a simple quartic root to zero, then check the Weierstrass map.
    a, b, c, d = sp.symbols("a b c d")
    i, j, _, _ = quartic_invariants((0, d, c, b, a))
    x = d / (4 * h) + c / 12
    y2 = d * d * (d * h + c * h * h + b * h**3 + a * h**4) / (16 * h**4)
    assert sp.cancel(y2 - (4 * x**3 - i * x / 12 - j / 432)) == 0


def test_fixed_regular_tensors_and_both_local_equations():
    lax, h = fixed_lax_jet(1)
    (b0,) = fixed_b_jet(0)
    inv = sp.SparseMatrix(face(FIXED).inv())
    assert lax == sp.eye(64) and h == density(FIXED)
    assert b0 == embed(inv, 5, 0) * embed(inv, 5, 2)
    assert verify_fixed_intertwiners() == (True, True)
    assert [
        int(residue_matrix(k, d, 1009, 7, 373).det())
        for k, d in (("fixed_lax", 64), ("fixed_b", 32), ("fixed_a", 64))
    ] == [302, 784, 355]


def test_fixed_biquadratic_rll_and_invertibility():
    assert verify_fixed_pair() == (True, 9484)


@pytest.mark.parametrize("n", [6, 8, 10])
def test_fixed_elliptic_transfer_commutes(n):
    u, y = map(Q, certificate("fixed_curve")["rational_test_point"])
    assert y * y == fixed_curve(u)
    t = transfer(uncheck(fixed_lax(u, y)), 4, n // 2)
    period = floquet(n, FIXED)
    assert t * period == period * t


def test_rotation_symbolic_coefficients_all_entries():
    assert verify_regular_jet() == (True, True, True)
    assert verify_half_step()


def test_rotation_uniformization_and_branch_points():
    s, w, u = sp.symbols("s w u")
    a, b = chart(s)
    x, y = spectral_coordinate(s, w), spectral_y(s, w)
    assert sp.cancel(y * y - rotation_curve(s, x)) == 0
    assert sp.cancel(uniformizer(s, x, y) - w) == 0
    assert sp.cancel(sp.discriminant(rotation_curve(s, u), u) - 16 * b) == 0
    assert sp.cancel(rotation_curve(0, u) - (1 - 256 * u)) == 0
    assert sp.cancel(rotation_curve(1, u) - (1 - 96 * u) ** 2) == 0
    data = certificate("rotation_family")
    _, _, numerator, denominator = next(t for t in data["L"] if t[:2] == [16, 28])
    assert data["coefficients"][numerator[0]][0] == []
    assert len(numerator) == len(denominator) and numerator[-1] == denominator[-1]


@pytest.mark.parametrize("s", [Q(1, 2), Q(1, 3), Q(2, 3)])
def test_independent_rational_specializations(s):
    data = certificate("rotation_" + str(s).replace("/", "_"))
    w = Q(1, 96)

    def evaluate(coeffs):
        return sum(c * w**j for j, c in enumerate(coeffs))

    lax, b = tensors(s, w)
    for key, matrix in (("L", lax), ("B", b)):
        part = data[key]
        vals = [evaluate(a) / evaluate(d) for a, d in part["formulas"]]
        assert matrix == sp.SparseMatrix(
            matrix.rows, matrix.cols, {(i, j): vals[k] for i, j, k in part["entries"]}
        )
    a, c = chart(s)
    assert b[0, 0] == rotation(s)[0] ** 2 * (1 + 64 * w) ** 2 / (1 + a * w + c * w * w)
    r = rotation_pair(s, w, Q(1, 160))
    assert determinant_witness(r, 10007) != 0


@pytest.mark.parametrize("n,s", [(6, Q(1, 3)), (8, Q(2, 3))])
def test_rotation_transfer_and_full_alu(n, s):
    w, z = Q(1, 96), Q(1, 160)
    lax, _ = tensors(s, w)
    t = transfer(uncheck(lax), 4, n // 2)
    t2 = transfer(uncheck(tensors(s, z)[0]), 4, n // 2)
    period = floquet(n, rotation(s))
    assert t * t2 == t2 * t and t * period == period * t
    g = face(rotation(s))
    step = embed(g, 4, 0) * embed(g, 4, 1)
    a = intertwiner_a(s, w)
    assert embed(a, 8, 2) * embed(lax, 8, 0) * embed(step, 8, 4) == embed(
        step, 8, 0
    ) * embed(lax, 8, 2) * embed(a, 8, 0)


def test_yang_baxter_three_spectral_points():
    assert yang_baxter_sample(Q(1, 2), Q(1, 96), Q(1, 160), Q(1, 256))


def test_boundary_formula_matches_exact_intertwiner():
    from rule54.boundary import boundary_matrix

    s = Q(1, 2)
    x, y = Q(1, 96), Q(1, 160)
    lu, lv = tensors(s, x)[0], tensors(s, y)[0]
    r = rotation_pair(s, x, y)
    assert r * boundary_matrix(lv, lu) == r[51, 51] * boundary_matrix(lu, lv)
    identity = sp.SparseMatrix.eye(64)
    assert boundary_matrix(identity, identity) == sp.eye(256)


def test_factorized_monomial_face_full_rll_alu_ybe():
    from rule54.flip_face import tensors as flip, exchange
    from rule54.charges import density
    from rule54.model import face, embed

    b, c, u, v, z = sp.symbols("b c u v z")
    lu, bh = flip(b, c, u)
    lv, _ = flip(b, c, v)
    gate = face((0, b, c, 0))
    h = embed(bh, 7, 2) * embed(lu, 7, 0) * embed(gate, 7, 4) - embed(
        gate, 7, 0
    ) * embed(lu, 7, 1) * embed(bh, 7, 0)
    assert not h.applyfunc(sp.factor).todok()
    assert lu.subs(u, 0) == sp.eye(64)
    assert (
        not (lu.diff(u).subs(u, 0) - density((0, b, c, 0))).applyfunc(sp.factor).todok()
    )
    r = exchange(b, c, v, u).diagonal()
    ud, vd = lu.diagonal(), lv.diagonal()
    residual = {
        r[word % 256] * vd[word // 16] * ud[word % 64]
        - ud[word // 16] * vd[word % 64] * r[word // 4]
        for word in range(1024)
    }
    assert all(sp.cancel(x) == 0 for x in residual)
    r1, r2 = exchange(b, c, z, v).diagonal(), exchange(b, c, z, u).diagonal()
    assert all(sp.cancel(x) == 0 for x in {r[i] * r1[i] - r2[i] for i in range(256)})
    assert set(r.subs(v, u)) == {1}
    boundary, _ = tensors(1, u)
    assert set(boundary.todok()) == {(i, i) for i in range(64)}
