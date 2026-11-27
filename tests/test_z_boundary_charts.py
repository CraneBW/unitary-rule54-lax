import sympy as sp


def test_diagonal_and_triangular_rational_boundary_weights():
    from rule54.boundary_charts import verify_boundary, verify_diagonal_support

    assert verify_boundary("x0")
    assert verify_boundary("p0")
    assert verify_diagonal_support()


def test_inverse_chart_for_symmetric_stochastic_face():
    from rule54.physical_dressing import complex_lax, complex_a, physical_curve_value
    from rule54.model import face, embed, floquet
    from rule54.transfer import transfer, uncheck

    f = tuple(map(sp.Rational, ("1/3", "2/3", "2/3", "1/3")))
    s = sp.Symbol("s")
    g = sp.Poly(physical_curve_value(f, s), s)
    assert sp.expand(g.as_expr() - (1 + 64 * s / 3) ** 2) == 0
    u = sp.Rational(1, 127)
    y = 1 + 64 * u / 3
    local = complex_lax(f, u, y)
    a = complex_a(f, u, y)
    k = embed(face(f), 4, 0) * embed(face(f), 4, 1)
    assert embed(a, 8, 2) * embed(local, 8, 0) * embed(k, 8, 4) == embed(
        k, 8, 0
    ) * embed(local, 8, 2) * embed(a, 8, 0)
    row = transfer(uncheck(local), 4, 3)
    dynamics = floquet(6, f)
    assert row * dynamics == dynamics * row


def test_full_domain_and_reflected_charge_gauges():
    from rule54.physical_dressing import verify_reflection_gauges, verify_even_exponents
    from rule54.boundary_charts import verify_chart_domains
    from rule54.hard_support import verify_negative_hard_support

    assert verify_chart_domains()
    assert verify_reflection_gauges()
    assert verify_even_exponents()
    assert verify_negative_hard_support()


def test_triangular_diagonal_and_zero_diagonal_entry_charts():
    from rule54.physical_dressing import complex_lax, complex_a
    from rule54.model import face, embed

    for f in [
        (1, 0, 0, 3),
        (2, 4, 0, 4),
        (1, 0, 4, 3),
        (1, 1, 2, 0),
        (0, 4, 3, 5),
        (0, 3, 2, 0),
    ]:
        u = sp.Rational(1, 137)
        local = complex_lax(f, u)
        assert complex_lax(f, 0) == sp.eye(64)
        exchange = complex_a(f, u)
        k = embed(face(f), 4, 0) * embed(face(f), 4, 1)
        residual = embed(exchange, 8, 2) * embed(local, 8, 0) * embed(k, 8, 4) - embed(
            k, 8, 0
        ) * embed(local, 8, 2) * embed(exchange, 8, 0)
        assert all(sp.cancel(v) == 0 for v in residual.todok().values())
