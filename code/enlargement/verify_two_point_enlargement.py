#!/usr/bin/env python3
"""Exact certificates for the two-point enlargement obstruction.

Standard library only; polynomial arithmetic over
Z[s,t,p,q,q00,q01,q02,q11,q12,q22].

Checks a dense arbitrary tensor with the abstract hypotheses, and both
component configurations for selectors on the quantum point triangle.
Every degree -2, weight-seven path is checked; no rank computation occurs.
"""
from functools import lru_cache
from itertools import permutations
import json

NAMES = ['s', 't', 'p', 'q', 'q00', 'q01', 'q02', 'q11', 'q12', 'q22']
ZERO = (0,) * len(NAMES)
ONE = {ZERO: 1}


def ca(a, b):
    r = dict(a)
    for m, c in b.items():
        r[m] = r.get(m, 0) + c
        if not r[m]: del r[m]
    return r


def cs(a, c): return {m: c * d for m, d in a.items() if c * d}


def cm(a, b):
    r = {}
    for m, c in a.items():
        for n, d in b.items():
            k = tuple(x + y for x, y in zip(m, n))
            r[k] = r.get(k, 0) + c * d
            if not r[k]: del r[k]
    return r


def csum(xs):
    r = {}
    for x in xs: r = ca(r, x)
    return r


def dot(a, b): return csum(cm(x, y) for x, y in zip(a, b))


def put(r, w, c):
    r[w] = ca(r.get(w, {}), c)
    if not r[w]: del r[w]


def plus(*ps):
    r = {}
    for p in ps:
        for w, c in p.items(): put(r, w, c)
    return r


def scale(p, c): return {w: cm(v, c) for w, v in p.items() if cm(v, c)}
def neg(p): return {w: cs(c, -1) for w, c in p.items()}


def mul(*ps):
    r = {(): ONE}
    for p in ps:
        nxt = {}
        for w, c in r.items():
            for v, d in p.items(): put(nxt, w + v, cm(c, d))
        r = nxt
    return r


def polynomial_string(p):
    if not p: return '0'
    terms = []
    for monomial, coefficient in sorted(p.items()):
        factors = [name if power == 1 else f'{name}^{power}'
                   for name, power in zip(NAMES, monomial) if power]
        terms.append(str(coefficient) + ('*' + '*'.join(factors) if factors else ''))
    return ' + '.join(terms)


VARIABLES = [{tuple(int(i == j) for j in range(len(NAMES))): 1}
             for i in range(len(NAMES))]
PAIRS = [(i, j) for i in range(3) for j in range(i, 3)]
ZNAMES = [f'z{i}{j}' for i, j in PAIRS]
GROUPS = [['x0', 'x1', 'x2', 'X'], ['y0', 'y1', 'y2', 'Y'], ZNAMES + ['Z']]
META = {}
for typ, gs in enumerate(GROUPS):
    for g in gs:
        META[g] = (typ, (typ + 1) % 3, 0, 1)
        META[g + '*'] = ((typ + 1) % 3, typ, -1, 2)
for i in range(3): META[f't{i}'] = (i, i, -2, 3)


@lru_cache(None)
def paths(src, weight, degree, end):
    if weight == 0: return ((),) if src == end and degree == 0 else ()
    if degree > 0: return ()
    r = []
    for g, (s, t, q, w) in META.items():
        if s == src and w <= weight:
            r.extend((g,) + tail for tail in paths(t, weight - w, degree - q, end))
    return tuple(r)


def check(name, tensor, a, b, u, v, mu, lam, P, wvec, rho):
    # Check the hypotheses directly, before constructing the differential.
    contract = lambda f: [[csum(cm(f[k], tensor.get((i, j, k), {}))
                                     for k in range(6)) for j in range(3)] for i in range(3)]
    assert contract(mu) == [[cm(ai, vj) for vj in v] for ai in a]
    assert contract(lam) == [[cm(ui, bj) for bj in b] for ui in u]
    assert all(not dot(row, b) for row in P)
    for k in range(6):
        assert not csum(cm(P[i][j], tensor.get((i, j, k), {}))
                        for i in range(3) for j in range(3))
    assert not dot(rho, a)
    assert not dot(rho, wvec)
    eta = [csum(cm(wvec[i], P[i][j]) for i in range(3)) for j in range(3)]
    ru, ev = dot(rho, u), dot(eta, v)
    assert ru and ev
    assert not dot(eta, b)

    dg = {g: {} for g in META}
    W = {(f'x{i}', f'y{j}', ZNAMES[k]): c for (i, j, k), c in tensor.items() if c}
    for i, c in enumerate(a):
        if c: W[(f'x{i}', 'Y', 'Z')] = c
    for j, c in enumerate(b):
        if c: W[('X', f'y{j}', 'Z')] = c
    for zname, q in zip(ZNAMES, VARIABLES[4:]): W[('X', 'Y', zname)] = q
    for word, c in W.items():
        for t in range(3): put(dg[word[t] + '*'], (word[(t + 1) % 3], word[(t + 2) % 3]), c)
    for vertex in range(3):
        for gs in GROUPS:
            for g in gs:
                src, dst, _, _ = META[g]
                if src == vertex: put(dg[f't{vertex}'], (g, g + '*'), ONE)
                if dst == vertex: put(dg[f't{vertex}'], (g + '*', g), cs(ONE, -1))

    def differential(poly):
        r = {}
        for word, c in poly.items():
            q = 0
            for i, g in enumerate(word):
                sign = -1 if q % 2 else 1
                for tail, d in dg[g].items():
                    put(r, word[:i] + tail + word[i + 1:], cs(cm(c, d), sign))
                q += META[g][2]
        return r

    gs = {g: {(g,): ONE} for g in META}
    vector = lambda labels, coefficients: plus(*(scale(gs[g], c) for g, c in zip(labels, coefficients) if c))
    aa, uu = vector(GROUPS[0][:3], a), vector(GROUPS[0][:3], u)
    bb, vv = vector(GROUPS[1][:3], b), vector(GROUPS[1][:3], v)
    z = vector(ZNAMES, VARIABLES[4:])
    rs, ss = vector([g + '*' for g in ZNAMES], lam), vector([g + '*' for g in ZNAMES], mu)
    X, Y, Z, Xs, Ys, Zs = [gs[g] for g in ['X', 'Y', 'Z', 'X*', 'Y*', 'Z*']]
    alpha, beta = dot(lam, VARIABLES[4:]), dot(mu, VARIABLES[4:])
    C = plus(mul(z, uu), scale(mul(Z, X), alpha))
    A = plus(mul(vv, z), scale(mul(Y, Z), beta))
    B = plus(mul(z, rs), scale(mul(Z, Zs), alpha), neg(scale(mul(Ys, Y), alpha)))
    S = plus(mul(ss, z), scale(mul(Zs, Z), beta), neg(scale(mul(X, Xs), beta)))
    D = plus(mul(Xs, X), neg(mul(Y, Ys)))
    assert differential(B) == mul(C, bb)
    assert differential(S) == mul(aa, A)
    assert differential(D) == plus(mul(bb, Z, X), neg(mul(Y, Z, aa)))
    omega = plus(neg(mul(B, Z, X, A)), mul(C, D, A), mul(C, Y, Z, S))
    assert not differential(omega)
    ell = {}
    for i, zi in enumerate(ZNAMES):
        for j in range(3):
            for k, zk in enumerate(ZNAMES):
                prefix = cm(cm(mu[i], rho[j]), lam[k])
                if not prefix: continue
                for d in range(3):
                    c = cm(prefix, eta[d])
                    if c: put(ell, (zi, f'x{j}', 'Y', 'Y*', f'y{d}', zk), c)
                    for h in range(3):
                        for e in range(3):
                            c = cm(cm(prefix, wvec[h]), P[e][d])
                            if c: put(ell, (zi, f'x{j}', f'x{h}*', f'x{e}', f'y{d}', zk), c)
    pairing = csum(cm(c, ell.get(word, {})) for word, c in omega.items())
    expected = cs(cm(cm(alpha, beta), cm(ru, ev)), -1)
    assert pairing == expected and pairing
    boundaries = paths(2, 7, -2, 0)
    touched = 0
    for word in boundaries:
        q = 0
        value = {}
        hit = False
        for i, g in enumerate(word):
            sign = -1 if q % 2 else 1
            for tail, c in dg[g].items():
                target = word[:i] + tail + word[i + 1:]
                if target in ell:
                    hit = True
                    value = ca(value, cs(cm(c, ell[target]), sign))
            q += META[g][2]
        assert not value, (name, word, polynomial_string(value))
        touched += hit
    assert len(boundaries) == 51639
    return {'name': name, 'status': 'PASS',
            'hypotheses_checked': ['m(mu)=a tensor v', 'm(lambda)=u tensor b',
                                   'P annihilates R', 'P(-,b)=0', 'rho(a)=rho(w)=0',
                                   'eta=P(w,-)', 'rho(u)*eta(v) is nonzero'],
            'rho_on_u': polynomial_string(ru), 'eta_on_v': polynomial_string(ev),
            'alpha': polynomial_string(alpha), 'beta': polynomial_string(beta),
            'nonzero_pairing': '-alpha*beta*rho(u)*eta(v)',
            'expanded_cycle_word_count': len(omega), 'functional_word_count': len(ell),
            'all_boundary_candidates': len(boundaries), 'boundary_candidates_touched': touched,
            'cycle_and_all_boundary_identities_over_polynomial_ring': True}


def check_sklyanin_geometry():
    # Reuse six independent indeterminates; their temporary geometric names
    # are p,q,r,y0,y1,y2, independently of the names used above.
    p, q, r, y0, y1, y2 = VARIABLES[:6]
    M = [[cm(r, y0), cm(p, y2), cm(q, y1)],
         [cm(q, y2), cm(r, y1), cm(p, y0)],
         [cm(p, y1), cm(q, y0), cm(r, y2)]]
    det = {}
    for sigma in permutations(range(3)):
        inv = sum(sigma[i] > sigma[j] for i in range(3) for j in range(i+1, 3))
        term = ONE
        for i in range(3): term = cm(term, M[i][sigma[i]])
        det = ca(det, cs(term, (-1)**inv))
    cube = lambda x: cm(cm(x, x), x)
    expected = ca(cm(ca(ca(cube(p), cube(q)), cube(r)), cm(cm(y0, y1), y2)),
                  cs(cm(cm(cm(p, q), r), ca(ca(cube(y0), cube(y1)), cube(y2))), -1))
    assert det == expected
    # The six relation vectors pair to zero with all three stated forms.
    forms = []
    relations = []
    for i, j, d in [(1, 2, 0), (2, 0, 1), (0, 1, 2)]:
        forms.append({(d, d): r, (i, j): p, (j, i): q})
        relations.append({(i, j): r, (d, d): cs(p, -1)})
        relations.append({(j, i): r, (d, d): cs(q, -1)})
    assert all(not csum(cm(c, form.get(ij, {})) for ij, c in relation.items())
               for form in forms for relation in relations)
    discriminant = (2**3 + 3**3 + 5**3)**3 - 27*(2*3*5)**3
    cubic = lambda a: 3*sum(x**3 for x in a) - 16*a[0]*a[1]*a[2]
    assert discriminant == 3367000
    assert cubic((1, 2, 3)) == 12 and cubic((2, 3, 5)) == 0
    return {'status': 'PASS',
            'determinant_identity': '(p^3+q^3+r^3)*y0*y1*y2-p*q*r*(y0^3+y1^3+y2^3)',
            'all_18_relation_annihilator_pairings_zero': True,
            'pqr_235_smoothness_discriminant': discriminant,
            'example_first_selector_cubic_value': 12,
            'example_second_selector_cubic_value': 0,
            'scope': 'Polynomial determinant and annihilator identities; the rank-two and graph arguments are proved in the text.'}


def main():
    s, t, p, q = VARIABLES[:4]
    zero = {}
    tensor = {}
    for k, (i, j) in enumerate(PAIRS):
        tensor[i, j, k] = ONE
        tensor[j, i, k] = ONE if i == j else cs(ONE, -1)
    a, v = [s, t, zero], [s, cs(t, -1), zero]
    mu = [cm(s, s), cs(cm(s, t), -1), zero, cs(cm(t, t), -1), zero, zero]
    b, u = [p, q, zero], [p, cs(q, -1), zero]
    lam = [cm(p, p), cm(p, q), zero, cs(cm(q, q), -1), zero, zero]
    P = [[zero, zero, q], [zero, zero, cs(p, -1)], [q, cs(p, -1), zero]]
    same = check('quantum: both selectors on the same coordinate line', tensor,
                 a, b, u, v, mu, lam, P, [zero, zero, ONE], [t, cs(s, -1), zero])
    b, u = [p, zero, q], [p, zero, cs(q, -1)]
    lam = [cm(p, p), zero, cm(p, q), zero, zero, cs(cm(q, q), -1)]
    P = [[zero, q, zero], [q, zero, cs(p, -1)], [zero, cs(p, -1), zero]]
    different = check('quantum: selectors on different coordinate lines', tensor,
                      a, b, u, v, mu, lam, P, [zero, ONE, zero], [zero, zero, ONE])

    # A dense arbitrary tensor checks that the functional argument does not
    # depend on symmetry or skew-symmetry of the potential.
    const = lambda n: cs(ONE, n)
    P = [[zero, zero, const(2)], [const(3), zero, const(5)], [ONE, zero, const(7)]]
    dense = {(0, 0, 0): ONE, (1, 1, 1): ONE}
    for k in range(2, 6):
        entries = {(i, j): (2*k+3*i+j) % 7 - 3 for i in range(3) for j in range(3) if (i, j) != (2, 0)}
        entries[2, 0] = -(2*entries[0, 2] + 3*entries[1, 0] + 5*entries[1, 2] + 7*entries[2, 2])
        for (i, j), c in entries.items():
            if c: dense[i, j, k] = const(c)
    abstract = check('dense tensor satisfying the abstract hypotheses', dense,
                     [ONE, zero, zero], [zero, ONE, zero], [zero, ONE, zero], [ONE, zero, zero],
                     [ONE, zero, zero, zero, zero, zero], [zero, ONE, zero, zero, zero, zero],
                     P, [zero, zero, ONE], [zero, ONE, zero])
    print(json.dumps({'status': 'PASS', 'coefficient_ring': 'Z['+','.join(NAMES)+']',
                      'cases': [same, different, abstract],
                      'sklyanin_geometry': check_sklyanin_geometry(),
                      'interpretation': 'Exact polynomial non-boundary certificates. The proof uses upper semicontinuity for parameter specializations; it makes no assertion of regularity from bounded-degree checks.'}, indent=2))


if __name__ == '__main__': main()
