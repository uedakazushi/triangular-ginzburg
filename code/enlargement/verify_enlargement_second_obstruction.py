#!/usr/bin/env python3
"""An incidence-free simultaneous enlargement with an explicit weight-5 class.

Pure Python, exact integer arithmetic. Reconstructs the potential, computes
the four-term cycle, and tests a nine-word coefficient functional against
EVERY degree -2 weight-5 path with endpoints 0 -> 2.

This proves failure of one enlargement, not nonexistence for the type 447.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json


def add(out, key, value):
    out[key] = out.get(key, 0) + value
    if not out[key]:
        del out[key]


def check(z_coefficients=(0, 1, 0, 0, 0, 0)):
    groups = [[f'x{i}' for i in range(3)] + ['X'],
              [f'y{i}' for i in range(3)] + ['Y'],
              [f'z{i}{j}' for i in range(3) for j in range(i, 3)] + ['Z']]
    metadata = {}
    for t, gs in enumerate(groups):
        for g in gs:
            metadata[g] = (t, (t + 1) % 3, 0, 1)
            metadata[g + '*'] = ((t + 1) % 3, t, -1, 2)
    for v in range(3):
        metadata[f't{v}'] = (v, v, -2, 3)
    W = {}
    for i in range(3):
        for j in range(i, 3):
            W[(f'x{i}', f'y{j}', f'z{i}{j}')] = 1
            W[(f'x{j}', f'y{i}', f'z{i}{j}')] = 1
    W[('x0', 'Y', 'Z')] = 1
    W[('X', 'y1', 'Z')] = 1
    assert len(z_coefficients) == 6
    assert z_coefficients[0] == z_coefficients[3] == 0
    for name, coefficient in zip(groups[2][:-1], z_coefficients):
        if coefficient:
            W[('X', 'Y', name)] = coefficient
    dg = {g: {} for g in metadata}
    for w, c in W.items():
        for t in range(3):
            add(dg[w[t] + '*'], (w[(t + 1) % 3], w[(t + 2) % 3]), c)
    for v in range(3):
        for gs in groups:
            for a in gs:
                src, dst, _, _ = metadata[a]
                if src == v:
                    add(dg[f't{v}'], (a, a + '*'), 1)
                if dst == v:
                    add(dg[f't{v}'], (a + '*', a), -1)

    def differential(word):
        out = {}
        q = 0
        for i, g in enumerate(word):
            sign = 1 if q % 2 == 0 else -1
            for tail, c in dg[g].items():
                add(out, word[:i] + tail + word[i + 1:], sign * c)
            q += metadata[g][2]
        return out

    @lru_cache(None)
    def paths(src, weight):
        if weight == 0:
            return (((), 0, src),)
        out = []
        for g, (s, t, q, w) in metadata.items():
            if s == src and w <= weight:
                for tail, tq, end in paths(t, weight - w):
                    out.append(((g,) + tail, q + tq, end))
        return tuple(out)

    theta = {
        ('z11*', 'Z', 'X', 'y0'): 1,
        ('x1', 'X*', 'X', 'y0'): -1,
        ('x1', 'Y', 'Y*', 'y0'): 1,
        ('x1', 'Y', 'Z', 'z00*'): -1,
    }
    functional = {
        ('x0', 'y1', 'z11', 'z11*'): 1,
        ('x0', 'y1', 'y0*', 'y0'): 1,
        ('x0', 'x1*', 'x1', 'y1'): 1,
        ('x0', 'x2*', 'x1', 'y2'): 1,
        ('x0', 'x2*', 'x2', 'y1'): -1,
        ('x1', 'y0', 'z11', 'z11*'): -1,
        ('x1', 'y0', 'y0*', 'y0'): -1,
        ('x1', 'y1', 'y1*', 'y0'): 1,
        ('z11*', 'Z', 'X', 'y0'): 1,
    }
    total = {}
    for w, c in theta.items():
        for v, d in differential(w).items():
            add(total, v, c * d)
    assert not total
    assert sum(functional.get(w, 0) * c for w, c in theta.items()) == 1
    boundaries = [w for w, q, end in paths(0, 5) if q == -2 and end == 2]
    contributions = []
    for w in boundaries:
        dw = differential(w)
        hits = {v: c * functional[v] for v, c in dw.items() if v in functional}
        assert sum(hits.values()) == 0, (w, hits)
        if hits:
            contributions.append({'boundary': ' '.join(w),
                                  'terms': [{'word': ' '.join(v), 'signed_value': c}
                                            for v, c in hits.items()]})
    # The no-incidence assertion for yz and zx uses the injectivity of
    # multiplication by a nonzero linear form V -> Sym^2(V), in the proof.
    # The xy assertion is a direct coefficient comparison.
    assert ('x0', 'y1', 'z01') in W and ('x1', 'y0', 'z01') in W
    return {
        'status': 'PASS',
        'field': 'any characteristic zero field',
        'type': [4, 4, 7],
        'base': 'symmetric regular (3,3,6)',
        'first_two_selectors': ['x0', 'y1'],
        'third_selector_coefficients_in_order_00_01_02_11_12_22': z_coefficients,
        'cycle_weight': 5,
        'cycle_degree': -1,
        'cycle_endpoints': [0, 2],
        'cycle_terms': [{'word': ' '.join(w), 'coefficient': c} for w, c in theta.items()],
        'cycle_differential_zero': True,
        'functional_terms': [{'word': ' '.join(w), 'coefficient': c} for w, c in functional.items()],
        'functional_on_cycle': 1,
        'all_boundary_candidates': len(boundaries),
        'boundary_candidates_with_nonzero_individual_contributions': len(contributions),
        'cancelling_boundary_contributions': contributions,
        'functional_annihilates_all_boundaries': True,
        'conclusion': 'The three selector incidence-avoidance conditions are NOT sufficient.',
        'scope': 'One nonregular enlargement of a regular base; no nonexistence assertion for type 447.'
    }


if __name__ == '__main__':
    main_result = check()
    tests = [(0, 0, 0, 0, 0, 0)]
    for i in (1, 2, 4, 5):
        v = [0] * 6
        v[i] = 1
        tests.append(tuple(v))
    family_results = [check(v) for v in tests]
    main_result['uniform_family_certificate'] = {
        'method': 'd eta and ell d are affine-linear in the four free z coefficients; test the origin and its four coordinate unit vectors.',
        'test_vectors': tests,
        'all_five_exact_checks_pass': all(r['status'] == 'PASS' for r in family_results),
        'parameter_space': 'z00=z11=0; all other four z coefficients arbitrary',
        'nonzero_selector_required_for_geometric_statement': True,
    }
    print(json.dumps(main_result, indent=2))
