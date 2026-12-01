#!/usr/bin/env python3
"""Exact 56 by 160 Macaulay matrices and specified integer maximal minors.

The fixed sixteen-term example is independent of the fifteen-term nodal example.
No search or previously generated certificate is needed as input.
"""
from itertools import product, permutations, combinations
import json
from certificate_io import data_path

def monomials(degree, n=4):
    if n == 1:
        return [(degree,)]
    return [(i,) + t for i in range(degree, -1, -1)
            for t in monomials(degree - i, n - 1)]


def mul(a, b):
    out = {}
    for u, c in a.items():
        for v, d in b.items():
            w = tuple(x + y for x, y in zip(u, v))
            out[w] = out.get(w, 0) + c * d
    return {w: c for w, c in out.items() if c}


def permutation_sign(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))


def matrix_of_forms(T, axis):
    entries = [[{} for _ in range(4)] for _ in range(4)]
    for w, c in T.items():
        v = tuple(int(i == w[axis]) for i in range(4))
        entries[w[(axis + 1) % 3]][w[(axis + 2) % 3]][v] = c
    return entries


def submaximal_minors(T, axis):
    M = matrix_of_forms(T, axis)
    result = []
    for rows in combinations(range(4), 3):
        for cols in combinations(range(4), 3):
            f = {}
            for p in permutations(range(3)):
                term = {(0, 0, 0, 0): permutation_sign(p)}
                for i in range(3):
                    term = mul(term, M[rows[i]][cols[p[i]]])
                for w, c in term.items():
                    f[w] = f.get(w, 0) + c
            result.append({w: c for w, c in f.items() if c})
    return result


def macaulay(T, axis, degree=5):
    basis = monomials(degree)
    index = {w: i for i, w in enumerate(basis)}
    cols = []
    labels = []
    for minor_index, f in enumerate(submaximal_minors(T, axis)):
        for u in monomials(degree - 3):
            column = [0] * len(basis)
            for v, c in f.items():
                w = tuple(x + y for x, y in zip(u, v))
                column[index[w]] += c
            cols.append(column)
            labels.append([minor_index, list(u)])
    return [[col[i] for col in cols] for i in range(len(basis))], labels


def pivot_columns(matrix, p=101):
    a = [[v % p for v in row] for row in matrix]
    r = 0
    pivots = []
    for j in range(len(a[0])):
        k = next((k for k in range(r, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        inv = pow(a[r][j], -1, p)
        a[r][j:] = [(v * inv) % p for v in a[r][j:]]
        for i in range(r + 1, len(a)):
            c = a[i][j]
            if c:
                a[i][j:] = [(x - c * y) % p for x, y in zip(a[i][j:], a[r][j:])]
        pivots.append(j)
        r += 1
        if r == len(a):
            break
    return pivots


def det_mod(matrix, p):
    a = [[v % p for v in row] for row in matrix]
    det = 1
    for j in range(len(a)):
        k = next((k for k in range(j, len(a)) if a[k][j]), None)
        if k is None:
            return 0
        if k != j:
            a[j], a[k] = a[k], a[j]
            det = -det
        pivot = a[j][j]
        det = det * pivot % p
        inv = pow(pivot, -1, p)
        for i in range(j + 1, len(a)):
            c = a[i][j] * inv % p
            if c:
                a[i][j:] = [(x - c * y) % p for x, y in zip(a[i][j:], a[j][j:])]
    return det % p


def det_integer(matrix):
    """Fraction-free Bareiss elimination, entirely over the integers."""
    a = [row[:] for row in matrix]
    previous, sign = 1, 1
    for k in range(len(a) - 1):
        pivot_row = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def certify(T, p=101):
    axes = []
    for axis in range(3):
        M, labels = macaulay(T, axis)
        columns = pivot_columns(M, p)
        assert len(columns) == 56
        minor = [[row[j] for j in columns] for row in M]
        determinant = det_mod(minor, p)
        assert determinant
        integer_determinant = det_integer(minor)
        assert integer_determinant % p == determinant
        axes.append(dict(axis_zero_based=axis, shape=[56, 160],
                         rank_mod_prime=56, prime=p,
                         all_rows_used=True, minor_columns_zero_based=columns,
                         minor_column_labels=[labels[j] for j in columns],
                         minor_determinant_integer=str(integer_determinant),
                         minor_determinant_mod_prime=determinant))
    return dict(status="PASS", tensor_shape=[4, 4, 4],
                tensor=[dict(indices_zero_based=w, coefficient=c) for w, c in sorted(T.items())],
                polynomial_conventions="Variables s0,s1,s2,s3; descending lex monomials; minors lex rows then lex columns; multiplier monomials descending lex.",
                method="Integer coefficient matrices; pivot selection modulo a prime followed by exact integer Bareiss determinants. Proves no rank<=2 contraction over algebraic closure.",
                scope="The all-degree Ginzburg regularity follows from the independent Koszul-filtration theorem in the Japanese paper; no finite-weight extrapolation is used.",
                axes=axes)


def main():
    terms = [((1,1,4),-1),((1,2,1),1),((1,2,2),1),((1,4,3),-1),
             ((2,2,3),1),((2,3,3),1),((2,3,4),-1),((2,4,2),1),
             ((3,1,1),-1),((3,2,3),-1),((3,3,1),1),((3,4,4),1),
             ((4,1,2),-1),((4,2,2),1),((4,3,4),1),((4,4,1),-1)]
    tensor = {tuple(i-1 for i in word): c for word,c in terms}
    result = certify(tensor)
    values = [int(axis['minor_determinant_integer']) for axis in result['axes']]
    assert values == [1369,251,-14939]
    target = data_path('contraction_certificate.json')
    target.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':'PASS','integer_determinants':values}))


if __name__ == '__main__':
    main()
