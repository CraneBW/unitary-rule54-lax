from rule54.phase_elliptic import STOCHASTIC, verify_phase
from rule54.core_curve import verify_core_curve


def test_continuous_determinant_phase_on_equal_mixing_faces():
    assert verify_phase() == (True, 84)


def test_independent_stochastic_parameter_at_beta_one_quarter():
    assert verify_phase(family=STOCHASTIC) == (True, 170)


def test_two_variable_quartic_and_factored_discriminant_from_exact_jets():
    assert verify_core_curve()


def test_native_twelve_orders_on_three_variable_chart_and_four_parameter_orbit():
    from rule54.generic_jet import generic_jet, native_lax_jet
    from rule54.charges import certificate, density
    from rule54.model import floquet
    from rule54.transfer import logarithmic_charge
    import sympy as sp

    data = certificate("generic_jet_order12")
    result = generic_jet(data["max_order"])
    from rule54.core_curve import verify_native_quartic

    assert verify_native_quartic(result)
    measured = [
        [
            k,
            sum(map(bool, v)),
            max(p.total_degree() for p in v),
            den.total_degree(),
            sum(len(p) for p in v),
        ]
        for k, (v, den) in enumerate(result)
    ]
    assert measured == data["coefficient_statistics"]
    face = (2, 3, 4, 7)
    jet = native_lax_jet(face)
    selected = data["crosscheck"]["2,3,4,7"]
    for i, j in ((0, 0), (0, 2), (16, 4), (63, 63)):
        assert [str(row[i, j]) for row in jet] == selected["L" + str((i, j))]
    assert jet[0] == sp.eye(64) and jet[1] == density(face)
    charge = logarithmic_charge(jet[:5], 3)
    dynamics = floquet(6, face)
    assert charge * dynamics == dynamics * charge


def test_nonzero_spectral_points_on_the_two_continuous_lines():
    import sympy as sp
    from rule54.phase_elliptic import PHASE, phase_tensors, phase_geometry, _face
    from rule54.curve import tangent_point
    from rule54.transfer import transfer, uncheck
    from rule54.model import floquet

    q, u = sp.symbols("q u")
    for family, point, n in (
        (PHASE, sp.Rational(2, 3), 6),
        (STOCHASTIC, sp.Rational(2, 5), 8),
    ):
        curve, disc, _ = phase_geometry(family)
        assert disc.subs(q, point)
        pol = sp.Poly(curve.subs(q, point), u)
        x, y = tangent_point([pol.nth(i) for i in range(5)], 1)
        assert x
        lax, _ = phase_tensors(point, x, y, family)
        row = transfer(uncheck(lax), 4, n // 2)
        dynamics = floquet(n, _face(point, family))
        assert row * dynamics == dynamics * row


def test_two_deformation_quartic_splits_over_explicit_biquadratic_extension():
    import sympy as sp
    from rule54.charges import certificate

    data = certificate("complex_core_quartic")
    A, D, u = sp.symbols("A D u")

    def block(terms):
        return sum(
            sp.Rational(c) * (D - A * A) ** i * A ** (2 * j) for i, j, c in terms
        )

    coeff = [block(n) / block(d) for n, d in data["normalized_g_coefficients"]]
    one, b, c = map(sp.sympify, data["quadratic_split"]["factor_coefficients_in_u"])
    assert one == 1
    factors = [one, b, c]
    for k in range(5):
        assert (
            sp.cancel(
                sum(
                    f * factors[k - i].subs(A, -A)
                    for i, f in enumerate(factors)
                    if 0 <= k - i <= 2
                )
                - coeff[k]
            )
            == 0
        )
    assert (
        sp.factor(
            b * b
            - 4 * c
            - 4096 * (D - A * A) * ((D + 1) ** 2 - 4 * A * A) / (A - D) ** 2
        )
        == 0
    )


def test_balanced_elliptic_tangent_and_joint_spectral_interchange(pytestconfig):
    from rule54.phase_tangent import verify
    from rule54.cyclic18 import verify as verify_period
    from rule54.charges import certificate
    from rule54.boundary import forced_vacuum
    from rule54.phase_elliptic import PHASE

    parent = pytestconfig.cache.mkdir("exact-integer-grids")
    assert verify(workers=4, temporary_parent=parent) == (True, 28200)
    assert verify_period(data=certificate("phase_tangent_r")["period18"])
    assert forced_vacuum([(i, j) for i, j, *_ in certificate(PHASE)["L"]]) == {(3, 3)}
