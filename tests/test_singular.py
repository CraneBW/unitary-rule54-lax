import sympy as sp

from rule54.model import embed, face, floquet, stochastic
from rule54.charges import highest_range_witness
from rule54.physical_dressing import _mirror
from rule54.singular import (
    singular_density,
    singular_lax,
    verify_singular_density,
    verify_singular_exchanges,
    verify_singular_limit,
)
from rule54.transfer import transfer, uncheck


def test_rank_one_lax_limit_and_two_polynomial_exchanges():
    assert verify_singular_limit()
    assert verify_singular_density()
    assert verify_singular_exchanges()
    p, q, r, t = sp.symbols("p q r t")
    sigma = singular_density((p * q, p * t, r * q, r * t))
    assert sigma**2 == sp.zeros(64)
    assert highest_range_witness(_mirror(sigma), -r * t)


def test_rank_one_rows_at_stochastic_and_complex_faces():
    half = sp.Rational(1, 2)
    for f in (stochastic(half, half), stochastic(1, 0), stochastic(0, 1), (1, 2, 3, 6)):
        gate = face(f)
        time = embed(gate, 4, 0) * embed(gate, 4, 1)
        ranks = [time.extract(range(q, 16, 2), range(q, 16, 2)).rank() for q in (0, 1)]
        assert ranks[0] <= 6 and ranks[1] == 7
        for n in (2, 4, 6, 8, 10):
            first = transfer(uncheck(singular_lax(f, half)), 4, n // 2)
            second = transfer(uncheck(singular_lax(f, -2)), 4, n // 2)
            evolution = floquet(n, f)
            assert first * evolution == evolution * first
            assert first * second == second * first


def test_unitary_and_stochastic_discriminant_factors():
    b, c, D, r, p = sp.symbols("b c D r p", nonzero=True)
    det = 1 - b - c
    product = (1 - b) * (1 - c)
    assert sp.expand(det**2 + det - 2 * product + b * (1 - b) + c * (1 - c)) == 0
    assert sp.expand((det + 1) ** 2 - 4 * product - (b - c) ** 2) == 0
    pole = D**2 * p - D**2 + D * p - p**2
    assert sp.factor(sp.discriminant(pole, p)) == D**2 * (D - 1) * (D + 3)
    assert sp.expand(pole.subs(p, D * r) - D**2 * (r * D - (1 - r + r**2))) == 0
    assert sp.cancel((D + 1) ** 2 - 4 * D * r - D * (2 + D + 1 / D - 4 * r)) == 0
    assert sp.expand((D + 1) ** 2 - 4 * D**2 - (1 - D) * (1 + 3 * D)) == 0
