import sympy as sp
from rule54 import dressed_rotation_face, dressed_rotation_transfer, floquet
from rule54.deformation_lift import check_lift, check_determinant_grades, lift_tensor
from rule54.determinant_slices import tensors as determinant_tensors
from rule54.rotation_lax import tensors
from rule54.boundary import determinantal_r
from rule54.r_matrix import _join, verify_rll
from flint import fmpq


def test_deformation_lift_symbolic_grading():
    assert check_lift() and check_determinant_grades()
    w = sp.Symbol("w")
    at_identity = determinant_tensors((1, 0, 0, 1), w)
    reference = tensors(0, w)
    for left, right in zip(at_identity, reference):
        assert all(sp.cancel(v) == 0 for v in (left - right).values())


def test_lifted_r_and_dressed_six_spin_transfers():
    s, u, v = map(sp.Rational, ("1/3", "1/96", "1/160"))
    base = [lift_tensor(tensors(s, w)[0], 2, "L") for w in (u, v)]
    result = determinantal_r(*base)

    def cast(m):
        return {ij: fmpq(int(x.p), int(x.q)) for ij, x in m.todok().items()}

    local_u, local_v = map(cast, base)
    assert verify_rll(_join(local_v, local_u), _join(local_u, local_v), cast(result))
    p = dressed_rotation_face(s, 2, 3)
    a, b = [dressed_rotation_transfer(6, s, w, 2, 3) for w in (u, v)]
    dynamic = floquet(6, p)
    assert a * b == b * a and a * dynamic == dynamic * a


def test_nondiagonal_special_unitary_with_two_phases():
    s, w = sp.Rational(1, 2), sp.Rational(1, 96)
    t, z = sp.I, (1 + sp.I) / sp.sqrt(2)
    p = tuple(sp.simplify(x) for x in dressed_rotation_face(s, t, z))
    face = sp.Matrix(2, 2, p)
    assert face.det() == 1 and face.H * face == sp.eye(2)
    row = dressed_rotation_transfer(4, s, w, t, z).applyfunc(sp.expand_complex)
    dynamic = floquet(4, p)
    assert all(
        sp.expand_complex(x) == 0 for x in (row * dynamic - dynamic * row).values()
    )


def test_negative_determinant_core_and_cyclic_witnesses(tmp_path):
    from rule54.tangent_r import verify
    from rule54.cyclic18 import verify as verify_period
    from rule54.charges import certificate
    from flint import fmpq, fmpq_poly

    core = certificate("det_minus_core")
    full = certificate("det_minus_one")
    x = fmpq_poly([0, 1])
    diagonal = (3 * x - 1) / 2
    from_core = [fmpq_poly(p) / m for p, k, m in core["coefficients"] if k == 0]
    from_full = [
        sum(
            (fmpq(n * 2**i * 3**j, m) * x**k * diagonal**h for i, j, k, h, n in terms),
            fmpq_poly(),
        )
        for terms, m in full["coefficients"]
    ]
    for name in ("L", "B"):
        assert len(full[name]) == len(core[name])
        for (i, j, a, b), (r, c, u, v) in zip(full[name], core[name], strict=True):
            assert (i, j) == (r, c) and [from_core[z] for z in u] == [
                from_full[z] for z in a
            ]
            assert [from_core[z] for z in v] == [from_full[z] for z in b]
    assert verify_period(data=certificate("det_minus_tangent_r")["period18"])
    assert verify(workers=4, temporary_parent=tmp_path, family="det_minus_core") == (
        True,
        9894,
    )
