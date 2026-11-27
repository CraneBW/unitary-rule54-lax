"""Contraction schedules for the integer Sutherland identity checker."""

from .charges import certificate
from .conservation import pad
from .r_surface import setup
from collections import defaultdict, Counter
from functools import lru_cache


def join(left, right):
    rows = defaultdict(list)
    for (k, j), v in right.items():
        rows[k].append((j, v))
    out = defaultdict(list)
    for (i, k), v in left.items():
        for j, w in rows[k]:
            out[i, j].append((v, w))
    return out


def collect(table, ordered=False):
    unique = {}
    mat = {}
    for k, terms in table.items():
        if not ordered:
            terms = sorted((min(a, b), max(a, b)) for a, b in terms)
        form = tuple(sorted(terms))
        mat[k] = unique.setdefault(form, len(unique))
    return list(unique), mat


def signed(a, b):
    out = {}
    for k in a.keys() | b.keys():
        ct = Counter(a.get(k, []))
        ct.subtract(b.get(k, []))
        lst = tuple(sorted((i, j, n) for (i, j), n in ct.items() if n))
        if lst:
            out[k] = lst
    u = {}
    mp = {}
    for k, form in out.items():
        mp[k] = u.setdefault(form, len(u))
    return list(u), mp


@lru_cache(maxsize=1)
def plan():
    f = certificate("rotation_family")
    ls = [(i, j) for i, j, *_ in f["L"]]
    hs = [(i, j) for i, j, *_ in certificate("q3")["entries"]]
    xs = [divmod(i, 256) for i in setup()[3]]
    L = {xy: i for i, xy in enumerate(ls)}
    H = {xy: i for i, xy in enumerate(hs)}
    X = {xy: i for i, xy in enumerate(xs)}
    e, E = collect(join(pad(L, 6, 2, 0), pad(L, 6, 0, 2)))
    d, D = collect(join(pad(L, 6, 4, 0), pad(E, 8, 0, 2)), True)
    # rhs canonical operand order: both sides use h first and D second
    r1 = join(pad(H, 6, 0, 4), D)
    r2 = join(D, pad(H, 6, 4, 0))
    r2 = {k: [(b, a) for a, b in t] for k, t in r2.items()}
    k, K = signed(r1, r2)
    x1 = join(pad(X, 8, 2, 0), pad(L, 6, 0, 4))
    x2 = join(pad(L, 6, 4, 0), pad(X, 8, 0, 2))
    x2 = {q: [(b, a) for a, b in t] for q, t in x2.items()}
    a, A = signed(x1, x2)
    eq = sorted({(A.get(i, -1), K.get(i, -1)) for i in A.keys() | K.keys()})
    return (ls, hs, xs), (e, d, k, a), eq
