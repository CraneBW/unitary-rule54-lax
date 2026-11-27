from rule54.charges import certificate
from rule54.r_surface import verify_surface


def test_two_independent_spectral_coordinates():
    assert verify_surface(certificate("rotation_r_surface")) == (True, 5767, 817998)


def test_generic_ybe_injectivity_witness():
    from sympy import Rational
    from rule54.rotation_lax import tensors

    for denominator in (96, 160, 256):
        lax, _ = tensors(1, Rational(1, denominator))
        assert set(lax.todok()) == {(i, i) for i in range(64)}


def test_three_rll_pairs_for_every_rotation():
    from rule54.exact_jobs import exact_map
    from rule54.r_deformation import verify, evaluate_at
    from rule54.r_matrix import determinant_witness

    data = [
        certificate("rotation_r_s_" + pair) for pair in ("96_160", "96_256", "160_256")
    ]
    assert exact_map(verify, data, 2) == [(True, 312)] * 3
    for item in data:
        w = item["rank_witness"]
        assert determinant_witness(evaluate_at(item, w["s"]), w["p"]) == w["det"] != 0


def test_elliptic_yang_baxter_triples_and_determinant_pairs():
    from rule54.exact_jobs import exact_map
    from sympy import Rational
    from rule54.determinant_slices import tensors
    from rule54.r_matrix import (
        verify_elliptic_triple,
        solve_rational,
        determinant_witness,
    )

    data = certificate("elliptic_triples")
    assert all(exact_map(verify_elliptic_triple, data["elliptic_fibres"], 3))
    for row in data["determinant_pairs"].values():
        ps = tuple(map(Rational, row["params"]))
        r = solve_rational(
            tensors(ps, Rational(row["w_u"]))[0], tensors(ps, Rational(row["w_v"]))[0]
        )
        assert determinant_witness(r, row["prime"]) == row["det_mod_prime"] != 0
