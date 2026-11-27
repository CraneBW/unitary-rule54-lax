"""Six-spin realization of the diagonal circuit which rescales the off-diagonal face."""

from collections import defaultdict
from functools import lru_cache
import sympy as sp
from .charges import certificate, density, _formulas
from .conservation import _trace_cell, difference, pad
from .model import PARAMETERS, soliton_weight
from .deformation_lift import lift_tensor
from .transfer import transfer, uncheck


def cell_weight(first, second):
    """Nearest-cell summand of C, including the two isolated-spin terms."""
    o, e = divmod(first, 2)
    p, f = divmod(second, 2)
    return o * e + e * p + 2 * (1 - o) * e * (1 - p) + 2 * (1 - e) * p * (1 - f)


def _sector(aux):
    first, last = divmod(aux, 4)
    return first // 2, first % 2 if first // 2 else 0, last % 2


def _basis(lax):
    entries = {}
    for a in range(16):
        p, i = divmod(a, 4)
        if not i % 2:
            entries[a, a] = 1
            continue
        for b in range(16):
            if _sector(b) == _sector(a) and lax[b, 4 * p + i]:
                entries[b, a] = lax[b, 4 * p + i]
    return sp.SparseMatrix(16, 16, entries)


def _hard_gauge(lax, basis):
    eye = sp.eye(4)
    return (
        sp.kronecker_product(eye, basis.inv()) * lax * sp.kronecker_product(basis, eye)
    )


def _dress_hard(matrix, z):
    entries = {}
    for (r, c), v in matrix.todok().items():
        o, b = divmod(r, 16)
        a, i = divmod(c, 4)
        exponent = (
            cell_weight(o, b // 4)
            - cell_weight(a % 4, i)
            + cell_weight(b // 4, b % 4)
            - cell_weight(a // 4, a % 4)
        )
        if z is not None:
            entries[r, c] = v * z**exponent
        elif exponent == 0:
            entries[r, c] = v
    return sp.SparseMatrix(64, 64, entries)


def _normalized_partial_trace(matrix):
    return sp.SparseMatrix(
        matrix.rows // 4, matrix.cols // 4, _trace_cell(matrix.todok())
    )


@lru_cache(maxsize=24)
def _tangent_correction(params, z):
    h = density(params)
    # The even-ending columns of the virtual basis are constant coordinate vectors.
    b1 = _basis(h)
    for j in range(0, 16, 2):
        b1[j, j] = 0
    eye = sp.eye(4)
    native = _dress_hard(
        h - sp.kronecker_product(eye, b1) + sp.kronecker_product(b1, eye), z
    )
    a, b, c, d = params
    desired = (a, sp.S.Zero, sp.S.Zero, d) if z is None else (a, b / z**2, c * z**2, d)
    return _divergence_gauge(density(desired) - native)


def _divergence_gauge(delta):
    eye = sp.eye(4)
    first = _normalized_partial_trace(delta)
    correction = first + sp.kronecker_product(eye, _normalized_partial_trace(first))
    if (
        sp.kronecker_product(correction, eye) - sp.kronecker_product(eye, correction)
        != delta
    ):
        raise ArithmeticError(
            "The two regular densities must differ by the virtual-gauge divergence"
        )
    return correction


def dressed_local(lax, params, z, u, *, match_tangent=True):
    """A regular 64-by-64 tensor with the off-diagonal face entries b/z²,c*z²."""
    z, u = map(sp.sympify, (z, u))
    if not z:
        raise ValueError("The physical gauge must be invertible")
    hard = _hard_gauge(lax, _basis(lax))
    local = _dress_hard(hard, z)
    if not match_tangent:
        return local
    correction = _tangent_correction(tuple(map(sp.sympify, params)), z)
    # A second regular virtual-gauge transformation aligns the chosen density itself.
    return _hard_gauge(local, sp.eye(16) + u * correction)


def verify_charge_dressing():
    """A local Laurent-polynomial divergence for Q6 on the four-variable face."""
    from sympy.polys.rings import ring

    a, b, c, d = PARAMETERS
    domain, *_ = ring("a,b,c,d,z", sp.QQ)
    zero = domain.zero
    h = [sp.cancel((a * d - b * c) ** 3 * w / 16) for w in _formulas("q3")]
    pol = [sp.Poly(w, a, b, c, d) for w in h]
    packed = certificate("q3")["entries"]
    weights = [soliton_weight(k, 8) for k in range(256)]
    support = pad({(i, j): k for i, j, k in packed}, 6, 1, 1)
    out = {}
    for (i, j), idx in support.items():
        delta = weights[i] - weights[j]
        co = defaultdict(int)
        for powers, weight in pol[idx].terms():
            b_degree, c_degree = powers[1:3]
            # A common monomial clears all negative powers of z.
            co[(*powers, 12 + 2 * (c_degree - b_degree))] += weight
            co[(*powers, 12 + delta)] -= weight
        if any(k[-1] < 0 and v for k, v in co.items()):
            raise ArithmeticError("The Laurent clearing exponent was too small")
        polynomial = domain.from_dict({k: v for k, v in co.items() if v})
        if polynomial:
            out[i, j] = polynomial
    current = {}
    traced = out
    for depth in range(1, 4):
        traced = _trace_cell(traced)
        for key, value in pad(traced, 8 - 2 * depth, 2 * (depth - 1), 0).items():
            current[key] = current.get(key, zero) + value
    current = {k: v for k, v in current.items() if v}
    divergence = difference(pad(current, 6, 0, 2), pad(current, 6, 2, 0), zero)
    return out == divergence, len(out), len(current)


def local_transfer(n, params, u, y=None):
    if n < 2 or n % 2:
        raise ValueError("A positive even spin length is required")
    return transfer(uncheck(complex_lax(params, u, y)), 4, n // 2)


def _descriptor(kind, a):
    if kind == "L":
        left, right = divmod(a, 4)
        return left, right, cell_weight(left, right)
    if kind == "K":
        o, e = divmod(a, 2)
        return 2 * o + (e ^ o), 2 * (o ^ e) + e, (0, 0, 1, -1)[a]
    raise ValueError("Expected a spectral row L or a physical row K")


def _pair_potential(top, bottom):
    return top[2] + bottom[2] + cell_weight(top[1], bottom[0])


def verify_time_weights():
    from itertools import product

    def choices(bit, left, right):
        return [(1 - bit, 0)] if left or right else [(j, 2 * (j - bit)) for j in (0, 1)]

    paths = 0
    for old, incoming in product(range(4), repeat=2):
        old_odd, old_even = divmod(old, 2)
        p, q = divmod(incoming, 2)
        for new_p, first in choices(p, old_even, q):
            for new_r, second in choices(old_even, old_odd, new_p):
                out, new = 2 * old_odd + new_r, 2 * new_p + q
                left, right, phi = _descriptor("K", old)
                ell, rho, new_phi = _descriptor("K", new)
                if (
                    out // 2 != left // 2
                    or out // 2
                    and out != left
                    or incoming % 2 != rho % 2
                    or incoming % 2
                    and incoming != rho
                ):
                    return False, paths
                if (
                    first + second
                    != cell_weight(out, ell)
                    - cell_weight(right, incoming)
                    + new_phi
                    - phi
                ):
                    return False, paths
                paths += 1
    return True, paths


def _route(params):
    a, b, c, d = map(sp.sympify, params)
    D = sp.cancel(a * d - b * c)
    p = sp.cancel(a * d)
    if D == 0:
        raise ValueError(
            "The prescribed density and inverse-gate chart require an invertible face"
        )
    if a == 0 and d == 0:
        return "monomial", None, 1
    if D == 1:
        return "det_one", None, 1
    inverse = (d / D, -b / D, -c / D, a / D)
    if a == 0:
        return "inverse", inverse, -D
    if b == 0 and c != 0:
        return "transpose", (a, c, b, d), 1
    if b * c == 0:
        return "x0", None, 1
    if p == 0:
        return "p0", None, 1
    singular = (
        sp.cancel(D**2 - p) == 0 or sp.cancel(D**2 * p - D**2 + D * p - p**2) == 0
    )
    if singular:
        if D**2 == 1:
            return "det_minus_core", None, 1
        return "inverse", inverse, -D
    return "elliptic", None, 1


def physical_curve_value(params, u):
    """Normalized radicand; rational charts use their uniformizer directly and return one."""
    from .complex_core import core_curve_value

    kind, new, scale = _route(params)
    if kind in ("inverse", "transpose"):
        return physical_curve_value(new, scale * u)
    if kind != "elliptic":
        return sp.S.One
    a, b, c, d = map(sp.sympify, params)
    return core_curve_value(-b * c, a * d, u)


def _raw(params, u, y, kind):
    from .complex_core import core_tensors
    from .boundary_charts import boundary_tensors

    a, b, c, d = map(sp.sympify, params)
    x, p = -b * c, a * d
    if kind == "det_minus_core":
        from .rotation_lax import tensors

        q = b * c / 3
        lax, half = tensors(q, u, family="det_minus_core")
        t = a / 2
        z = sp.sqrt(3 / b)
        source = (a, sp.Integer(3), q, d)
    else:
        if kind == "elliptic":
            lax, half = core_tensors(x, p, u, y)
        else:
            lax, half = boundary_tensors(kind, x + p, u)
        t = a
        z = sp.sqrt(1 / b) if b != 0 else None
        source = (a, sp.S.One, -x, p / a)
    local = lift_tensor(lax, t, "L")
    half = lift_tensor(half, t, "B")
    correction = _tangent_correction(source, z)
    return local, half, ("L", _basis(local), sp.eye(16) + u * correction), z


def _mirror(matrix):
    size = matrix.rows
    width = (size - 1).bit_length()
    reverse = [int(format(i, "0" + str(width) + "b")[::-1], 2) for i in range(size)]
    return sp.SparseMatrix(
        size,
        size,
        {(reverse[i], reverse[j]): v for (i, j), v in matrix.todok().items()},
    )


def _reflected(matrix, kind):
    if isinstance(matrix, sp.MatrixExpr) and not isinstance(matrix, sp.MatrixBase):
        size = matrix.rows
        bits = (int(size) - 1).bit_length()
        perm = sp.SparseMatrix(
            size,
            size,
            {
                (i, int(format(i, "0" + str(bits) + "b")[::-1], 2)): 1
                for i in range(size)
            },
        ).as_immutable()
        inner = sp.Inverse(matrix) if kind == "inverse" else sp.Transpose(matrix)
        return sp.MatMul(perm, inner, perm, evaluate=False)
    return _mirror(matrix.inv() if kind == "inverse" else matrix.T)


@lru_cache(maxsize=12)
def _reflection_correction(params, new, kind, scale):
    initial = density(new)
    tangent = _mirror(-scale * initial if kind == "inverse" else initial.T)
    return _divergence_gauge(density(params) - tangent)


def _simple(params, u, kind):
    if kind == "monomial":
        from .flip_face import tensors

        return tensors(params[1], params[2], u)
    from .determinant_slices import tensors

    return tensors(params, u, determinant=1)


def complex_lax(params, u, y=None):
    """Closed six-spin L, with the published four-parameter density as its tangent."""
    params = tuple(map(sp.sympify, params))
    kind, new, scale = _route(params)
    if kind in ("inverse", "transpose"):
        local = _reflected(complex_lax(new, scale * u, y), kind)
        return _hard_gauge(
            local, sp.eye(16) + u * _reflection_correction(params, new, kind, scale)
        )
    if kind in ("det_one", "monomial"):
        return _simple(params, u, kind)[0]
    raw, _, (_, basis, correction), z = _raw(params, u, y, kind)
    return _hard_gauge(_dress_hard(_hard_gauge(raw, basis), z), correction)


def _transform(base, left, right):
    if isinstance(base, sp.MatrixExpr) and not isinstance(base, sp.MatrixBase):
        return sp.MatMul(
            sp.Inverse(left.as_immutable()), base, right.as_immutable(), evaluate=False
        )
    return left.inv() * base * right


def _transport_exchange(base, source, target, z):
    def basis(rows, index, invert=False):
        a, b = rows[0][index], rows[1][index]
        return (
            sp.kronecker_product(a.inv(), b.inv())
            if invert
            else sp.kronecker_product(a, b)
        )

    def multiply(left, matrix, right):
        if isinstance(matrix, sp.MatrixExpr) and not isinstance(matrix, sp.MatrixBase):
            return sp.MatMul(
                left.as_immutable(), matrix, right.as_immutable(), evaluate=False
            )
        return left * matrix * right

    hard = multiply(basis(target, 1, True), base, basis(source, 1))

    def grades(rows):
        (a, s, _), (b, t, _) = rows
        return [
            _pair_potential(_descriptor(a, i), _descriptor(b, j))
            for i in range(s.rows)
            for j in range(t.rows)
        ]

    gs, gt = grades(source), grades(target)
    if isinstance(hard, sp.MatrixExpr) and not isinstance(hard, sp.MatrixBase):
        if z is not None:
            graded = multiply(
                sp.diag(*(z**k for k in gt)), hard, sp.diag(*(z ** (-k) for k in gs))
            )
        else:
            pieces = []
            for k in sorted(set(gs) & set(gt)):
                left = sp.diag(*(int(v == k) for v in gt))
                r = sp.diag(*(int(v == k) for v in gs))
                pieces.append(multiply(left, hard, r))
            graded = sp.MatAdd(*pieces, evaluate=False)
    else:
        entries = {}
        for (i, j), v in hard.todok().items():
            degree = gt[i] - gs[j]
            if z is not None:
                entries[i, j] = v * z**degree
            elif degree == 0:
                entries[i, j] = v
        graded = sp.SparseMatrix(hard.rows, hard.cols, entries)
    return multiply(basis(target, 2, True), graded, basis(source, 2))


def complex_a(params, u, y=None):
    """The checked six-spin time intertwiner A at the requested face."""
    from .model import embed

    params = tuple(map(sp.sympify, params))
    kind, new, scale = _route(params)
    if kind in ("inverse", "transpose"):
        a = _reflected(complex_a(new, scale * u, y), kind)
        g = sp.eye(16) + u * _reflection_correction(params, new, kind, scale)
        return _transform(
            a, sp.kronecker_product(sp.eye(4), g), sp.kronecker_product(g, sp.eye(4))
        )
    if kind in ("det_one", "monomial"):
        _, half = _simple(params, u, kind)
        return embed(half, 6, 1) * embed(half, 6, 0)
    _, half, configuration, z = _raw(params, u, y, kind)
    base = embed(half, 6, 1) * embed(half, 6, 0)
    gate = ("K", sp.eye(4), sp.eye(4))
    return _transport_exchange(base, (configuration, gate), (gate, configuration), z)


def complex_r(params, v, u, yv=None, yu=None):
    """The checked eight-spin R(v,u), with two independent spectral points."""
    from .boundary import determinantal_r

    params = tuple(map(sp.sympify, params))
    kind, new, scale = _route(params)
    if kind in ("inverse", "transpose"):
        r = _reflected(complex_r(new, scale * v, scale * u, yv, yu), kind)
        g = _reflection_correction(params, new, kind, scale)
        gu, gv = sp.eye(16) + u * g, sp.eye(16) + v * g
        return _transform(r, sp.kronecker_product(gu, gv), sp.kronecker_product(gv, gu))
    if kind == "monomial":
        from .flip_face import exchange

        return exchange(params[1], params[2], v, u)
    if kind == "det_one":
        return determinantal_r(_simple(params, u, kind)[0], _simple(params, v, kind)[0])
    lu, _, cu, z = _raw(params, u, yu, kind)
    lv, _, cv, _ = _raw(params, v, yv, kind)
    return _transport_exchange(determinantal_r(lu, lv), (cv, cu), (cu, cv), z)


def verify_reflection_gauges():
    """Compare both reflected native densities modulo a two-cell divergence over Q(a,b,c,d)."""
    a, b, c, d = PARAMETERS
    det = a * d - b * c
    h = density()
    for f, transpose, scale in [
        ((d / det, -b / det, -c / det, a / det), False, det),
        ((a, c, b, d), True, 1),
    ]:
        source = density(f)
        ref = scale * _mirror(source.T if transpose else source)
        delta = (h - ref).applyfunc(sp.cancel)
        first = _normalized_partial_trace(delta)
        q = first + sp.kronecker_product(sp.eye(4), _normalized_partial_trace(first))
        residual = (
            delta
            - sp.kronecker_product(q, sp.eye(4))
            + sp.kronecker_product(sp.eye(4), q)
        )
        if any(sp.cancel(v) != 0 for v in residual.todok().values()):
            return False
    return True


def verify_even_exponents():
    """Carry the wall-current grading through the virtual basis, so z² is sufficient."""
    from itertools import product
    from .reconstruct import _supports
    from .transfer import current_grading

    support = set(_supports()[0])
    if not current_grading(support):
        return False
    g = (0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, -1, -1, -1, 0, -1)
    for old in range(1, 16, 2):
        for new in range(16):
            if (
                _sector(old) == _sector(new)
                and (new, old) in support
                and g[old] != g[new]
            ):
                return False
    for a in range(16):
        if (g[a] + int(a % 4 == 3) + cell_weight(a // 4, a % 4)) % 2:
            return False
    for a, b, o, i in product(range(16), range(16), range(4), range(4)):
        if (
            o // 2 != a // 8
            or i % 2 != b % 2
            or (o // 2 and o != a // 4)
            or (i % 2 and i != b % 4)
        ):
            continue
        if g[b] - g[a] != (o % 2) * (o // 2 - b // 8) - (i // 2) * (i % 2 - a % 2):
            continue
        e = (
            cell_weight(o, b // 4)
            - cell_weight(a % 4, i)
            + cell_weight(b // 4, b % 4)
            - cell_weight(a // 4, a % 4)
        )
        if e % 2:
            return False
    return True
