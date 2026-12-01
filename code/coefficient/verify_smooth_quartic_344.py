#!/usr/bin/env python3
"""Integer certificate for a 13-term regular (3,4,4) potential.

Only the Python standard library is required. The all-degree implication
smooth determinant quartic => Ginzburg regular is proved in the accompanying
Japanese theorem, not inferred from a finite Ginzburg weight calculation.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
from certificate_io import data_path

TERMS = [
    ((1, 1, 4), -1), ((1, 2, 1), 1), ((1, 2, 2), 1), ((1, 4, 3), -1),
    ((2, 2, 3), 1), ((2, 3, 3), 1), ((2, 3, 4), -1), ((2, 4, 2), 1),
    ((3, 1, 1), -1), ((3, 2, 3), -1), ((3, 3, 1), 1),
    ((3, 3, 2), 2), ((3, 4, 4), 1),
]
PIVOTS = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
          17, 18, 19, 20, 21, 22, 24, 25, 26, 29, 30, 31, 32, 33, 34,
          35, 36, 37, 40]
EXPECTED_DETERMINANT = -23122694635520000


def add(a, b, scale=1):
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, 0) + scale * c
        if not out[m]:
            del out[m]
    return out


def mul(a, b):
    out = {}
    for u, c in a.items():
        for v, d in b.items():
            m = tuple(u[i] + v[i] for i in range(3))
            out[m] = out.get(m, 0) + c * d
    return {m: c for m, c in out.items() if c}


def determinant4(matrix):
    out = {}
    for p in itertools.permutations(range(4)):
        term = {(0, 0, 0): 1}
        for i in range(4):
            term = mul(term, matrix[i][p[i]])
        inversions = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        out = add(out, term, (-1) ** inversions)
    return out


def derivative(poly, direction):
    out = {}
    for m, c in poly.items():
        if m[direction]:
            u = list(m)
            u[direction] -= 1
            out[tuple(u)] = m[direction] * c
    return out


def monomials(degree):
    return [(a, b, degree-a-b)
            for a in range(degree, -1, -1)
            for b in range(degree-a, -1, -1)]


def bareiss(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    sign, previous, divisions = 1, 1, 0
    for k in range(n-1):
        pivot_row = next((i for i in range(k, n) if a[i][k]), None)
        if pivot_row is None:
            return 0, divisions
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = a[i][j]*pivot-a[i][k]*a[k][j]
                quotient, remainder = divmod(numerator, previous)
                assert remainder == 0, 'non-exact Bareiss division'
                a[i][j] = quotient
                divisions += 1
            a[i][k] = 0
        previous = pivot
    return sign*a[-1][-1], divisions


def certify():
    matrix = [[{} for _ in range(4)] for _ in range(4)]
    for (i, j, k), c in TERMS:
        unit = tuple(int(t == i-1) for t in range(3))
        matrix[j-1][k-1] = add(matrix[j-1][k-1], {unit: c})
    quartic = determinant4(matrix)
    expected_quartic = {
        (3,0,1):-1, (2,2,0):-1, (2,1,1):1, (1,2,1):1,
        (1,1,2):-2, (0,3,1):1, (0,2,2):-1, (0,1,3):2, (0,0,4):-2,
    }
    assert quartic == expected_quartic
    row_monomials = monomials(7)
    column_labels = [(i, m) for i in range(3) for m in monomials(4)]
    polynomials = [mul(derivative(quartic, i), {m: 1})
                   for i, m in column_labels]
    macaulay = [[p.get(m, 0) for p in polynomials] for m in row_monomials]
    assert len(macaulay) == 36 and len(macaulay[0]) == 45
    determinant, divisions = bareiss([[row[j] for j in PIVOTS] for row in macaulay])
    assert determinant == EXPECTED_DETERMINANT
    return {
        'status': 'PASS',
        'type': [3, 4, 4],
        'terms_one_based': [[list(ix), c] for ix, c in TERMS],
        'determinant_quartic': [
            {'exponents': list(m), 'coefficient': quartic[m]}
            for m in sorted(quartic, reverse=True)],
        'macaulay_map': '(k[x,y,z]_4)^3 -> k[x,y,z]_7, (h_i) -> sum h_i*partial_i(f)',
        'matrix_shape': [36, 45],
        'row_monomials': [list(m) for m in row_monomials],
        'column_labels': [
            {'derivative_zero_based': i, 'multiplier_exponents': list(m)}
            for i, m in column_labels],
        'minor_columns_zero_based': PIVOTS,
        'integer_minor_determinant': str(determinant),
        'bareiss_exact_divisions': divisions,
        'proved_consequences': [
            'Macaulay matrix has rank 36 over Q and every characteristic-zero extension',
            'Partial derivatives have no common projective zero',
            'The determinant plane quartic is smooth',
            'Tensor lies outside D344',
            'Ginzburg regular by the all-degree Koszul filtration theorem',
        ],
        'scope': 'Auxiliary polynomial degree 7 is not a Ginzburg weight cutoff. The certificate verifies the explicit hypothesis; all-degree regularity uses the Japanese theorem.',
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path,
                        default=data_path('smooth_quartic_344_certificate.json'))
    args = parser.parse_args()
    result = certify()
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False)+'\n')
    print(json.dumps({'status': result['status'], 'output': str(args.output),
                      'minor': result['integer_minor_determinant']}, ensure_ascii=False))


if __name__ == '__main__':
    main()
