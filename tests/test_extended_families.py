import pytest
import sympy as sp
from flint import fmpq_poly
from rule54.charges import certificate, charge6
from rule54.curve import quartic_invariants
from rule54.elliptic import verify, evaluate
from rule54.model import FIXED, reflection, face, embed, rotation
from rule54.reconstruct import reconstruct
from rule54.r_line import verify_line
from rule54.rotation_lax import verify_regular_jet, verify_half_step, tensors
from rule54.transfer import transfer, uncheck, shift_cells


@pytest.mark.parametrize(
    "name",
    [
        "stochastic_b1_4_c1_3",
        "stochastic_b1_2_c1_5",
        "complex_chart_2_3_4_7",
        "fixed_alternative",
    ],
)
def test_continuous_specialized_elliptic_fibres(name):
    data = certificate(name)
    assert verify(data) == (True, True, True, True)
    _, _, disc, j = quartic_invariants(data["g"])
    assert (
        disc
        and str(disc) == data["geometry"]["discriminant"]
        and str(j) == data["geometry"]["j"]
    )
    assert evaluate(data, 0, data["y_at_zero"])[0] == sp.eye(64)


def test_reconstruct_from_rational_face():
    assert reconstruct((2, 3, 4, 7)) == certificate("complex_chart_2_3_4_7")
    with pytest.raises(ValueError, match="chart"):
        reconstruct((2, 3, 5, 7))


def test_two_elliptic_normalizations_at_identical_deformation():
    old, new = certificate("fixed_lax"), certificate("fixed_alternative")
    assert quartic_invariants(old["g"])[3] != quartic_invariants(new["g"])[3]

    def entry(data, i, j):
        k = next(k for a, b, k in data["entries"] if (a, b) == (i, j))
        return tuple(fmpq_poly(p) for p in data["formulas"][k])

    a, b, d = entry(old, 0, 0)
    e, f, k = entry(old, 0, 2)
    assert not b and not f
    a, e = a // d, e // k
    assert a[1] * e[2] != a[2] * e[1] and entry(old, 16, 4)[1]
    a, b, d = entry(new["L"], 63, 63)
    assert not b and (a // d).degree() == 1 and entry(new["L"], 0, 0)[1]


def test_rll_degree_bound_all_spectral_points_on_line():
    assert verify_line(certificate("rotation_r_line")) == (True, True, 78)


def test_continuous_orthogonal_reflection_family():
    f = "reflection_family"
    assert verify_regular_jet(f) == (True, True, True) and verify_half_step(f)
    s = sp.Symbol("s")
    mat = sp.Matrix(2, 2, reflection(s))
    assert sp.cancel(mat.det() + 1) == 0 and (mat * mat - sp.eye(2)).applyfunc(
        sp.cancel
    ) == sp.zeros(2)
    p = sp.Rational(1, 3)
    lax, b = tensors(p, 0, family=f)
    g = face(reflection(p))
    assert lax == sp.eye(64) and b == embed(g, 5, 0) * embed(g, 5, 2)


@pytest.mark.parametrize("p", [FIXED, rotation(sp.Rational(1, 3))])
def test_logarithmic_derivative_six_sites(p):
    from rule54.charges import density

    h = density(p)
    # Each of the 3 local factors is I+x*h, so this interpolation computes
    # the derivative of the full periodic row exactly.
    t = [transfer(uncheck(sp.SparseMatrix.eye(64) + i * h), 4, 3) for i in range(4)]
    derivative = (-11 * t[0] + 18 * t[1] - 9 * t[2] + 2 * t[3]) / 6
    assert derivative == shift_cells(3, 2) * charge6(6, p)


@pytest.mark.parametrize(
    "name,n", [("stochastic_b1_4_c1_3", 6), ("stochastic_b1_2_c1_5", 8)]
)
def test_stochastic_transfer_away_from_origin(name, n):
    from rule54.curve import tangent_point
    from rule54.model import floquet

    data = certificate(name)
    u, y = tangent_point(data["g"], data["y_at_zero"])
    assert u != 0
    lax, _ = evaluate(data, u, y)
    t = transfer(uncheck(lax), 4, n // 2)
    period = floquet(n, tuple(map(sp.Rational, data["params"])))
    assert period * t == t * period


def test_three_complex_moduli_determinant_minus_one():
    from rule54.determinant_slices import verify_half_step, verify_regular_jet, tensors

    assert verify_regular_jet() == (True, True, True)
    assert verify_half_step()
    # A genuinely complex unitary with determinant -1, outside the real reflection slice.
    a, b = 3 * sp.I / 5, sp.Rational(4, 5)
    p = (a, b, b, a)
    assert sp.Matrix(2, 2, p).H * sp.Matrix(2, 2, p) == sp.eye(2)
    lax, h = tensors(p, 0)
    assert lax == sp.eye(64) and h.det() != 0


def test_full_support_witness_and_diagonal_boundary():
    from rule54.charges import density
    from rule54.model import PARAMETERS
    from rule54.determinant_slices import tensors

    h = density()
    v = sum(
        (-1) ** (left + r) * h[(left << 5) + 6 + r, (left << 5) + 24 + r]
        for left in (0, 1)
        for r in (0, 1)
    )
    assert sp.cancel(v + 64 * PARAMETERS[0] ** 4) == 0
    assert tensors((2, 0, 0, -sp.Rational(1, 2)), 0)[0] == sp.eye(64)


def test_full_special_unitary_hypersurface():
    from rule54.determinant_slices import tensors, verify_half_step, verify_regular_jet
    from rule54.model import floquet

    assert verify_regular_jet(1) == (True, True, True)
    assert verify_half_step(1)
    a, b = 3 * sp.I / 5, sp.Rational(4, 5)
    params = (a, b, -b, -a)
    face = sp.Matrix(2, 2, params)
    assert face.det() == 1 and face.H * face == sp.eye(2)
    w = sp.Rational(1, 96)
    lax, half = tensors(params, w)
    assert half[0, 0] == params[3] ** 2 * (1 + 64 * w) ** 2 / (
        1 + 32 * (3 + a * params[3]) * w + 4096 * a * params[3] * w * w
    )
    row = transfer(uncheck(lax), 4, 3)
    period = floquet(6, params)
    assert row * period == period * row
    assert tensors((sp.I, 0, 0, -sp.I), 0)[0] == sp.eye(64)


def test_generic_quartic_determinant_chart():
    from rule54.reconstruct import candidate_curve
    from rule54.curve import quartic_invariants

    for name in ("complex_chart_2_3_4_7", "fixed_alternative", "stochastic_b1_2_c1_5"):
        d = certificate(name)
        g = candidate_curve(d["params"])
        assert g == tuple(sp.Rational(k, d["g"][0]) for k in d["g"])
        _, _, disc, j = quartic_invariants(g)
        assert disc != 0 and j == sp.Rational(d["geometry"]["j"])
