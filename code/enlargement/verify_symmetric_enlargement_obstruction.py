#!/usr/bin/env python3
"""Exact polynomial certificate for every symmetric (3,3,6) enlargement.

No dependencies. Coefficients lie in Z[q00,q01,q02,q11,q12,q22].
Constructs a weight-seven cycle and a three-word coefficient functional.
Checks all 51,639 possible boundaries at the relevant endpoints and weight.
The generic nonzero pairing -q00*q11 implies failure for every specialization
by upper semicontinuity, as proved in the accompanying manuscript.
"""
from functools import lru_cache
import json


ZERO_EXP = (0,) * 6
ONE = {ZERO_EXP: 1}


def cp_add(a, b):
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, 0) + c
        if not out[m]:
            del out[m]
    return out


def cp_scale(a, c):
    return {m: c * d for m, d in a.items() if c * d}


def cp_mul(a, b):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            key = tuple(x + y for x, y in zip(m, n))
            out[key] = out.get(key, 0) + c * d
            if not out[key]:
                del out[key]
    return out


def add(out, w, c):
    out[w] = cp_add(out.get(w, {}), c)
    if not out[w]:
        del out[w]


def plus(*ps):
    out = {}
    for p in ps:
        for w, c in p.items():
            add(out, w, c)
    return out


def scale(p, c):
    return {w: cp_mul(v, c) for w, v in p.items() if cp_mul(v, c)}


def negative(p):
    return {w: cp_scale(c, -1) for w, c in p.items()}


def mul(*ps):
    out = {(): ONE}
    for p in ps:
        nxt = {}
        for w, c in out.items():
            for v, d in p.items():
                add(nxt, w + v, cp_mul(c, d))
        out = nxt
    return out


def main():
    z_names = ['z00', 'z01', 'z02', 'z11', 'z12', 'z22']
    variable_names = [s.replace('z', 'q') for s in z_names]
    variables = [{tuple(int(i == j) for j in range(6)): 1} for i in range(6)]
    groups = [['x0', 'x1', 'x2', 'X'], ['y0', 'y1', 'y2', 'Y'], z_names + ['Z']]
    metadata = {}
    for typ, gs in enumerate(groups):
        for g in gs:
            metadata[g] = (typ, (typ + 1) % 3, 0, 1)
            metadata[g + '*'] = ((typ + 1) % 3, typ, -1, 2)
    for v in range(3):
        metadata[f't{v}'] = (v, v, -2, 3)
    dg = {g: {} for g in metadata}
    W = {}
    for i in range(3):
        for j in range(i, 3):
            W[(f'x{i}', f'y{j}', f'z{i}{j}')] = ONE
            W[(f'x{j}', f'y{i}', f'z{i}{j}')] = ONE
    W[('x0', 'Y', 'Z')] = ONE
    W[('X', 'y1', 'Z')] = ONE
    for z, q in zip(z_names, variables):
        W[('X', 'Y', z)] = q
    for w, c in W.items():
        for typ in range(3):
            add(dg[w[typ] + '*'], (w[(typ + 1) % 3], w[(typ + 2) % 3]), c)
    for v in range(3):
        for gs in groups:
            for a in gs:
                src, dst, _, _ = metadata[a]
                if src == v:
                    add(dg[f't{v}'], (a, a + '*'), ONE)
                if dst == v:
                    add(dg[f't{v}'], (a + '*', a), cp_scale(ONE, -1))

    def differential(p):
        out = {}
        for word, c in p.items():
            q = 0
            for i, g in enumerate(word):
                sign = -1 if q % 2 else 1
                for tail, d in dg[g].items():
                    add(out, word[:i] + tail + word[i + 1:], cp_scale(cp_mul(c, d), sign))
                q += metadata[g][2]
        return out

    gens = {g: {(g,): ONE} for g in metadata}
    a, u, X = [gens[g] for g in ['x0', 'x1', 'X']]
    v, b, Y = [gens[g] for g in ['y0', 'y1', 'Y']]
    Z = gens['Z']
    r, s = gens['z11*'], gens['z00*']
    Xs, Ys, Zs = [gens[g] for g in ['X*', 'Y*', 'Z*']]
    z = plus(*(scale(gens[g], q) for g, q in zip(z_names, variables)))
    alpha, beta = variables[3], variables[0]
    C = plus(mul(z, u), scale(mul(Z, X), alpha))
    A = plus(mul(v, z), scale(mul(Y, Z), beta))
    B = plus(mul(z, r), scale(mul(Z, Zs), alpha), negative(scale(mul(Ys, Y), alpha)))
    S = plus(mul(s, z), scale(mul(Zs, Z), beta), negative(scale(mul(X, Xs), beta)))
    D = plus(mul(Xs, X), negative(mul(Y, Ys)))
    assert differential(B) == mul(C, b)
    assert differential(S) == mul(a, A)
    assert differential(D) == plus(mul(b, Z, X), negative(mul(Y, Z, a)))
    omega = plus(negative(mul(B, Z, X, A)), mul(C, D, A), mul(C, Y, Z, S))
    assert not differential(omega)
    ell = {
        ('z00', 'x1', 'Y', 'Y*', 'y0', 'z11'): 1,
        ('z00', 'x1', 'x2*', 'x0', 'y2', 'z11'): -1,
        ('z00', 'x1', 'x2*', 'x2', 'y0', 'z11'): 1,
    }
    value = {}
    for w, c in omega.items():
        if w in ell:
            value = cp_add(value, cp_scale(c, ell[w]))
    assert value == cp_scale(cp_mul(alpha, beta), -1)

    @lru_cache(None)
    def paths(src, weight, degree, end):
        if weight == 0:
            return ((),) if src == end and degree == 0 else ()
        if degree > 0:
            return ()
        out = []
        for g, (s0, t0, q0, w0) in metadata.items():
            if s0 == src and w0 <= weight:
                for tail in paths(t0, weight - w0, degree - q0, end):
                    out.append((g,) + tail)
        return tuple(out)

    boundaries = paths(2, 7, -2, 0)
    hits = []
    for word in boundaries:
        value = {}
        individual = []
        q = 0
        for i, g in enumerate(word):
            sign = -1 if q % 2 else 1
            for tail, c in dg[g].items():
                target = word[:i] + tail + word[i + 1:]
                if target in ell:
                    contribution = cp_scale(c, sign * ell[target])
                    value = cp_add(value, contribution)
                    individual.append({'word': ' '.join(target),
                                       'signed_constant_coefficient': contribution.get(ZERO_EXP, 0)})
            q += metadata[g][2]
        assert not value, word
        if individual:
            hits.append({'boundary': ' '.join(word), 'cancelling_terms': individual})
    assert len(boundaries) == 51639
    assert len(hits) == 2
    assert {hit['boundary'] for hit in hits} == {
        'z00 x1 t1 y0 z11', 'z00 x1 x2* z02* z11'}
    print(json.dumps({
        'status': 'PASS',
        'coefficient_ring': 'Z[q00,q01,q02,q11,q12,q22]',
        'base': 'regular symmetric (3,3,6)',
        'enlargement_type': [4, 4, 7],
        'first_two_selectors': ['x0', 'y1'],
        'third_selector': 'sum qij zij',
        'alpha': 'q11', 'beta': 'q00',
        'verified_differential_identities': ['d B = C b', 'd S = a A', 'd D = b Z X - Y Z a'],
        'cycle_formula': '-B Z X A + C D A + C Y Z S',
        'cycle_weight': 7, 'cycle_degree': -1, 'cycle_endpoints': [2, 0],
        'expanded_cycle_word_count': len(omega),
        'cycle_differential_zero_over_polynomial_ring': True,
        'functional': [{'word': ' '.join(w), 'coefficient': c} for w, c in ell.items()],
        'functional_pairing': '-q00*q11',
        'all_boundary_candidates': len(boundaries),
        'all_boundary_pairings_zero_over_polynomial_ring': True,
        'only_nonempty_cancellations': hits,
        'conclusion': 'Generic enlargement of the symmetric base has nonzero H^-1 in weight 7. Upper semicontinuity and GL3 covariance imply nonregularity of EVERY simultaneous enlargement of this fixed base.',
        'scope': 'Does not decide regularity existence for arbitrary potentials of type (4,4,7).'
    }, indent=2))


if __name__ == '__main__':
    main()
