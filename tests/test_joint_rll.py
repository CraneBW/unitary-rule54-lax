import pytest
import sympy as sp
from flint import fmpz, nmod_mat
from rule54.charges import certificate, highest_range_witness
from rule54.boundary import forced_vacuum, rotation_r
from rule54.cyclic18 import hankel_witness, verify as verify_period
from rule54.elliptic_tangent import verify as verify_elliptic
from rule54.tangent_r import verify as verify_rotation


def test_frozen_image_and_unbounded_charge_range():
    data = certificate("rotation_family")
    assert forced_vacuum([(i, j) for i, j, *rest in data["L"]]) == {(3, 3)}
    assert certificate("charge_range")["eigenvalue_and_endpoint"] == "-64*a^4"
    assert highest_range_witness()
    for name in certificate("elliptic_tangent_r")["fibres"]:
        block = certificate(name)
        assert forced_vacuum(
            [(i, j) for i, j, _ in block.get("L", block)["entries"]]
        ) == {(3, 3)}


def test_hankel_criterion_and_integer_accelerator(tmp_path):
    from rule54.tangent_native import compile_checker, verify_node as native
    from rule54.tangent_r import cramer, _fixed_deformation, _slope, verify_node
    from math import lcm

    for seq in ([1, 2, 2, 3, 4], [0, 1, 2, 3, 4], [0, 0, 0, 0, 0], [1, 2, 4, 8, 16]):
        direct = nmod_mat([[seq[i + j] for j in range(3)] for i in range(3)], 101).det()
        assert bool(hankel_witness(seq, 3, 101)) == bool(direct)
    r = cramer(3, 302)
    den = lcm(*(int(x.denominator) for x in r))
    rr = [x.numerator * (den // x.denominator) for x in r]
    local = {k: f(302) for k, f in _fixed_deformation(3).items()}
    _, h, hd = _slope(3)
    assert verify_node(local, h, hd, rr, den)
    lib = compile_checker(tmp_path)
    if lib:
        assert native(lib, local, h, hd, rr, den)
    rr[5] += fmpz(1)
    assert not verify_node(local, h, hd, rr, den)
    if lib:
        assert not native(lib, local, h, hd, rr, den)


def test_nine_cell_cyclicity_for_rotation_and_elliptic_deformations():
    assert verify_period()
    for meta in certificate("elliptic_tangent_r")["period18"].values():
        assert verify_period(data=meta)


@pytest.mark.parametrize(
    "name",
    [
        "fixed_lax",
        "fixed_alternative",
        "complex_chart_2_3_4_7",
        "stochastic_b1_4_c1_3",
        "stochastic_b1_2_c1_5",
    ],
)
def test_complete_elliptic_tangent(name):
    assert verify_elliptic(name) == (True, 369 if name == "fixed_lax" else 134)


def test_complete_rotation_tangent_grid(pytestconfig):
    # Keep the multi-GiB integer transpose on the project filesystem.
    parent = pytestconfig.cache.mkdir("exact-integer-grids")
    assert verify_rotation(workers=4, temporary_parent=parent) == (True, 40565)


def test_boundary_formula_at_new_parameter_and_spectra():
    from rule54.rotation_lax import tensors
    from rule54.r_matrix import verify_rll, _join, determinant_witness
    from flint import fmpq

    s, u, v = map(sp.Rational, ("3/7", "1/97", "2/315"))
    rr = rotation_r(s, v, u)

    def cast(mat):
        return {ij: fmpq(int(x.p), int(x.q)) for ij, x in mat.todok().items()}

    lu, lv = [cast(tensors(s, x)[0]) for x in (u, v)]
    assert verify_rll(_join(lv, lu), _join(lu, lv), cast(rr))
    assert determinant_witness(rr, 1000003)
