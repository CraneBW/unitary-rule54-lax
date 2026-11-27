import sympy as sp

from rule54.charges import certificate, charge6, density
from rule54.curve import fixed_lax_jet
from rule54.density_reconstruction import pivot_determinant
from rule54.generic_jet import native_lax_jet
from rule54.model import PARAMETERS, FIXED, embed, face, floquet, rotation
from rule54.rotation_lax import lax_jet, tensors
from rule54.short_rings import current
from rule54.source_hierarchy import source_normalization, source_normalized_lax
from rule54.transfer import transfer, uncheck


def test_generic_hamiltonian_centralizer_minor():
    d = certificate("source_hierarchy")
    assert len(d["rows"]) == len(d["columns"]) == 958
    assert pivot_determinant(FIXED, d, generator=charge6) == d["det_mod_prime"] == 576
    assert len(set(d["columns"])) == 958
    assert sum(d["kernel_basis_dimensions"].values()) + 958 == d["dimension"] == 1024
    det_one = d["determinant_one_floquet"]
    assert pivot_determinant(rotation(sp.Rational(1, 2)), det_one) == 674
    a, b, c, x = PARAMETERS
    h = density()
    for out, inp, wanted in (
        (3, 12, -64 * a**4),
        (12, 3, -64 * x**4 / (a * x - b * c) ** 3),
    ):
        total = sum(
            (-1) ** (left + right)
            * h[32 * left + 2 * out + right, 32 * left + 2 * inp + right]
            for left in range(2)
            for right in range(2)
        )
        assert sp.cancel(total - wanted) == 0


def test_source_cubic_normalizations():
    samples = certificate("source_hierarchy")["normalization_samples"]
    for name, data in samples.items():
        face = tuple(map(sp.Rational, data["face"]))
        if name == "published":
            jets = fixed_lax_jet(3)
        elif name == "elliptic_core":
            jets = native_lax_jet(face, 3)
        else:
            _, n, d = name.split("_")
            jets = lax_jet(sp.Rational(n, d), 3)
        steps = source_normalization(jets, face)
        assert [[str(x) for x in v[:3]] for v in steps] == data["quadratic_and_cubic"]
        assert [v[3].nnz() for v in steps] == data["virtual_gauge_nonzeros"]


def test_closed_source_normalization_on_a_periodic_row():
    s, u = sp.Rational(1, 2), sp.Rational(1, 8192)
    f = rotation(s)
    steps = source_normalization(lax_jet(s, 3), f)
    lax = source_normalized_lax(lambda w: tensors(s, w)[0], u, steps)
    row = transfer(uncheck(lax), 4, 3)
    (a, b, c, _), (d, e, g, _) = steps
    x = u + g * u**3
    w = x + c * x**2
    scale = (1 + a * x**2) * (1 + d * u**3)
    wall_base = (1 + b * x**2) * (1 + e * u**3)
    wall = sp.SparseMatrix.diag(*(wall_base ** current(i, 6) for i in range(64)))
    assert row == scale**3 * transfer(uncheck(tensors(s, w)[0]), 4, 3) * wall
    evo = floquet(6, f)
    assert row * evo == evo * row


def test_regular_time_intertwiner_kernel_obstruction_on_every_rank_one_face():
    a, b, c, d = sp.symbols("a b c d")
    gate = face((a * b, a * d, c * b, c * d))
    time = embed(gate, 4, 0) * embed(gate, 4, 1)
    # The first cell stays |10> at the input. A kernel vector on the second
    # cell and a unit-amplitude vector there disprove a right spectator factor.
    killed = sp.SparseMatrix(16, 1, {(8, 0): d, (10, 0): -b})
    assert time * killed == sp.zeros(16, 1)
    assert time[:, 9] == sp.SparseMatrix(16, 1, {(15, 0): 1})
