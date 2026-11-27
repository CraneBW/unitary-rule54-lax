import pytest
import sympy as sp
from rule54.gauge import diagonal, gauges, projective_moments, recover_invariants
from rule54.model import (
    PARAMETERS,
    FIXED,
    face,
    floquet,
    layer,
    rotation,
    stochastic,
    embed,
)
from rule54.transfer import transfer, shift_cells, uncheck


def test_face_convention():
    g = face(FIXED)
    assert (g[0, 0], g[0, 2], g[2, 0], g[2, 2]) == FIXED
    assert all(g[i ^ 2, i] == 1 for i in (1, 3, 4, 5, 6, 7))
    assert g.det() == -(FIXED[0] * FIXED[3] - FIXED[1] * FIXED[2])


@pytest.mark.parametrize("n", [2, 4, 6])
def test_gauge_all_physical_matrix_entries(n):
    z, eta = sp.Rational(3, 2), sp.I
    d = diagonal(n, z)
    for p in (0, 1):
        assert layer(n, p, gauges(FIXED, z)) * d == d * layer(n, p, FIXED)
    d = diagonal(n, z, eta)
    assert floquet(n, gauges(FIXED, z, eta)) * d == eta**n * d * floquet(n, FIXED)


def test_four_parameter_moments_and_inverse():
    a, b, c, d = PARAMETERS
    u2, u4 = floquet(2, PARAMETERS), floquet(4, PARAMETERS)
    m = projective_moments(a, b, c, d)
    for x, matrix, p in zip(m, (u2, u2, u4), (2, 4, 3)):
        assert sp.cancel((matrix**p).trace() / matrix.trace() ** p - x) == 0
    assert all(
        sp.cancel(x - y) == 0
        for x, y in zip(recover_invariants(*m), (a**4, b * c, d / a**3))
    )
    assert recover_invariants(*projective_moments(2, 3, 5, 7)) == (
        16,
        15,
        sp.Rational(7, 8),
    )


def test_zero_a_projective_classification():
    from collections import Counter
    from rule54.gauge import flip_cycle_power

    a, b, c, d = PARAMETERS
    k = b * c
    lam = sp.Symbol("lambda")
    char = floquet(2, PARAMETERS).charpoly(lam).as_expr()
    assert (
        sp.expand(
            char
            - (lam**4 - a**2 * lam**3 - 2 * k * lam**2 - d**2 * lam + (a * d - k) ** 2)
        )
        == 0
    )
    u = floquet(4, (0, b, c, d))
    expected = [
        4 * (k + 1) ** 2,
        3 * d**4,
        4 * (k**2 + 1) ** 2,
        10 * k * d**4 * (k + 2),
    ]
    for power, value in enumerate(expected, 2):
        assert sp.expand((u**power).trace() - value) == 0
    x = sp.Symbol("x")
    assert sp.gcd((x + 1) ** 2 + 2, (x + 2) ** 6 - x**6) == 1
    f = floquet(6, (0, b, c, 0))
    powers = [flip_cycle_power(i, 6) for i in range(64)]
    assert Counter(powers) == {1: 36, 2: 24, 3: 4}
    assert f * f == sp.diag(*(k**power for power in powers))


def test_reconstruct_density_from_periodic_commutators():
    from rule54.charges import certificate, density
    from rule54.density_reconstruction import pivot_determinant, reconstruct_density

    data = certificate("q6_pivots")
    assert len(data["columns"]) == 958 and pivot_determinant(FIXED, data) == 742
    assert reconstruct_density(FIXED) == density(FIXED)


def test_nondeformed_limits_and_spectral_distinction():
    s = sp.Symbol("s")
    f = sp.Matrix(2, 2, rotation(s))
    assert (f.T * f - sp.eye(2)).applyfunc(sp.cancel) == sp.zeros(2)
    assert rotation(0) == (1, 0, 0, 1)
    assert rotation(1) == (0, -1, 1, 0)
    assert tuple(sp.limit(x, s, sp.oo) for x in rotation(s)) == (-1, 0, 0, -1)
    u = floquet(4, rotation(s))
    normalized = (u * u).trace() / u.trace() ** 2
    assert sp.cancel(normalized - 5 - 32 * s**2 * (1 + s**4) / (1 - s**2) ** 4) == 0
    assert floquet(4, (0, 1, 1, 0)).trace() == 0


@pytest.mark.parametrize("n", [2, 4, 6, 8])
def test_floquet_row_and_regular_shift(n):
    g = face(FIXED)
    step = embed(g, 4, 0) * embed(g, 4, 1)
    assert transfer(uncheck(step, 4, 2), 4, n // 2) == shift_cells(n // 2) * floquet(
        n, FIXED
    )
    assert transfer(uncheck(sp.SparseMatrix.eye(64)), 4, n // 2) == shift_cells(
        n // 2, 2
    )


def test_stochastic_column_sums():
    g = floquet(6, stochastic(sp.Rational(1, 4), sp.Rational(1, 3)))
    assert sp.ones(1, 64) * g == sp.ones(1, 64)


def test_half_row_translation_and_conservation():
    from rule54.rotation_lax import tensors
    from rule54.transfer import current_grading
    from rule54.charges import certificate

    for name in ("fixed_lax", "det_plus_one", "det_minus_one", "rotation_family"):
        data = certificate(name)
        entries = data["entries"] if name == "fixed_lax" else data["L"]
        assert current_grading((r, c) for r, c, *_ in entries)

    n = 6
    s = sp.Rational(1, 3)
    p = rotation(s)
    half = transfer(uncheck(face(p), 4, 1), 4, n // 2)
    t = transfer(uncheck(tensors(s, sp.Rational(1, 96))[0]), 4, n // 2)
    assert half == shift_cells(n, dim=2) * layer(n, 0, p)
    assert half * half == shift_cells(n // 2) * floquet(n, p)
    assert half * t == t * half


def test_short_ring_cyclicity():
    from rule54.charges import certificate
    from rule54.short_rings import resultant

    d = certificate("short_ring_cyclicity")
    for row in d["witnesses"].values():
        face = tuple(map(sp.Rational, row["face"]))
        values = [resultant(face, n, d["prime"]) for n in d["lengths"]]
        assert values == row["resultants"] and all(values)


def test_triangular_projective_moduli_and_diagonal_dressing():
    from rule54.charges import certificate
    from rule54.model import soliton_weight
    from rule54.triangular import diagonal_step, potential, trace_monomials

    for key, terms in certificate("triangular_gauge")["traces"].items():
        n, p = map(int, key.split(","))
        assert trace_monomials(n, p) == {(i, j): m for i, j, m in terms}

    a, b, d = sp.symbols("a b d", nonzero=True)
    for n, p in [(2, 3), (4, 2)]:
        monomials = trace_monomials(n, p)
        expected = sum(m * a**i * d**j for (i, j), m in monomials.items())
        for triangular in [(a, b, 0, d), (a, 0, b, d)]:
            assert sp.expand((floquet(n, triangular) ** p).trace() - expected) == 0

    for n in (2, 4, 6, 8, 10):
        for word in range(1 << n):
            target, na, nd = diagonal_step(word, n)
            value = 4 * soliton_weight(word, n) - n
            assert -na + 9 * nd == value + potential(target, n) - potential(word, n)


def test_conserved_dressed_transfer_on_the_diagonal_face():
    from rule54.charges import certificate
    from rule54.triangular import diagonal_grade_separation, diagonal_transfer

    counts = certificate("triangular_gauge")["diagonal_transfer"][
        "ring_spins_and_distinct_current_slope_pairs"
    ]
    for n in (2, 4, 6, 8, 10, 12, 14):
        sectors = diagonal_grade_separation(n)
        assert len(sectors) == counts[str(n)]
        assert all(len(grades) == 1 for grades in sectors.values())
    a, d, root = sp.Rational(3, 2), sp.Rational(512, 3), 2
    for n in (4, 6):
        t = diagonal_transfer(n, a, d, root, sp.Rational(1, 96))
        u = floquet(n, (a, 0, 0, d))
        assert t * u == u * t
        assert t != shift_cells(n // 2, 2)
