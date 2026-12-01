#!/usr/bin/env python3
"""Exact finite-matrix certificate for the enlarged regular open in type 444.

The example is the symmetric tensor T_ijk = delta_(i=j=k) + 1.
All polynomial and determinant arithmetic in this file is over the integers.
Reduction modulo 101 is used only to choose columns.  The final square minors
are evaluated by fraction-free integer Bareiss elimination.
"""
from itertools import combinations, permutations, product
from pathlib import Path
from certificate_io import data_path
import argparse
import json


def monomials(degree, n):
    if n == 1:
        return [(degree,)]
    return [(i,) + rest for i in range(degree, -1, -1)
            for rest in monomials(degree - i, n - 1)]


def multiply(f, g):
    result = {}
    for a, x in f.items():
        for b, y in g.items():
            c = tuple(u + v for u, v in zip(a, b))
            result[c] = result.get(c, 0) + x * y
    return {a: x for a, x in result.items() if x}


def sign(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p))
                       for j in range(i + 1, len(p)))


def contraction_matrix(tensor, axis, plane_parameter=None):
    n = 4 if plane_parameter is None else 3
    variables = [{tuple(int(i == j) for i in range(n)): 1}
                 for j in range(n)]
    if plane_parameter is not None:
        t = plane_parameter
        first = {tuple(int(i == j) for i in range(3)): -t ** (j + 1)
                 for j in range(3) if t ** (j + 1)}
        variables = [first] + variables
    matrix = [[{} for _ in range(4)] for _ in range(4)]
    for w, coefficient in tensor.items():
        entry = matrix[w[(axis + 1) % 3]][w[(axis + 2) % 3]]
        for power, value in variables[w[axis]].items():
            entry[power] = entry.get(power, 0) + coefficient * value
    return [[{u: x for u, x in f.items() if x} for f in row]
            for row in matrix], n


def minors(matrix, size, nvars):
    result = []
    for rows in combinations(range(4), size):
        for columns in combinations(range(4), size):
            f = {}
            for p in permutations(range(size)):
                term = {(0,) * nvars: sign(p)}
                for j in range(size):
                    term = multiply(term, matrix[rows[j]][columns[p[j]]])
                for power, value in term.items():
                    f[power] = f.get(power, 0) + value
            result.append({u: x for u, x in f.items() if x})
    return result


def macaulay(tensor, axis, size, degree, plane_parameter=None):
    matrix, nvars = contraction_matrix(tensor, axis, plane_parameter)
    polys = minors(matrix, size, nvars)
    rows = monomials(degree, nvars)
    row_index = {u: j for j, u in enumerate(rows)}
    columns, labels = [], []
    for index, f in enumerate(polys):
        for multiplier in monomials(degree - size, nvars):
            column = [0] * len(rows)
            for power, coefficient in f.items():
                u = tuple(x + y for x, y in zip(multiplier, power))
                column[row_index[u]] += coefficient
            columns.append(column)
            labels.append([index, list(multiplier)])
    return [[column[j] for column in columns] for j in range(len(rows))], labels


def pivot_columns(matrix, prime=101):
    a = [[x % prime for x in row] for row in matrix]
    r, pivots = 0, []
    for column in range(len(a[0])):
        pivot = next((j for j in range(r, len(a)) if a[j][column]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inverse = pow(a[r][column], -1, prime)
        a[r][column:] = [x * inverse % prime for x in a[r][column:]]
        for j in range(r + 1, len(a)):
            scalar = a[j][column]
            if scalar:
                a[j][column:] = [(x - scalar * y) % prime
                                  for x, y in zip(a[j][column:], a[r][column:])]
        pivots.append(column)
        r += 1
        if r == len(a):
            break
    return pivots


def integer_determinant(matrix):
    a = [row[:] for row in matrix]
    previous, parity = 1, 1
    for k in range(len(a) - 1):
        pivot = next((j for j in range(k, len(a)) if a[j][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            parity = -parity
        diagonal = a[k][k]
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                numerator = a[i][j] * diagonal - a[i][k] * a[k][j]
                quotient, remainder = divmod(numerator, previous)
                assert remainder == 0
                a[i][j] = quotient
            a[i][k] = 0
        previous = diagonal
    return parity * a[-1][-1]


def certificate(tensor, axis, size, degree, plane_parameter=None):
    matrix, labels = macaulay(tensor, axis, size, degree, plane_parameter)
    columns = pivot_columns(matrix)
    assert len(columns) == len(matrix)
    determinant = integer_determinant([[row[j] for j in columns] for row in matrix])
    assert determinant != 0
    return dict(axis_zero_based=axis, contraction_minor_size=size,
                auxiliary_degree=degree, plane_parameter=plane_parameter,
                matrix_shape=[len(matrix), len(matrix[0])],
                all_rows_used=True, selected_columns_zero_based=columns,
                selected_column_labels=[labels[j] for j in columns],
                integer_determinant=str(determinant),
                column_selection_prime=101,
                determinant_mod_101=determinant % 101)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path,
                        default=data_path('finite_locus_symmetric_certificate.json'))
    args = parser.parse_args()
    tensor = {w: 1 + int(w[0] == w[1] == w[2])
              for w in product(range(4), repeat=3)}
    checks = []
    for axis in range(3):
        checks.append(certificate(tensor, axis, 2, 5))
        checks.append(certificate(tensor, axis, 3, 7, 2))
    result = dict(status='PASS', field='Q', tensor_shape=[4, 4, 4],
                  tensor=[dict(indices_zero_based=list(w), coefficient=c)
                          for w, c in tensor.items()],
                  formula='T_ijk = delta_(i=j=k) + 1',
                  checks=checks,
                  scope='Exact sufficient open-locus certificate. The all-degree Koszul proof is in the Japanese paper. Auxiliary degrees are not Ginzburg weights.',
                  monomial_order='Descending lexicographic exponent tuples; minors ordered lexicographically by rows and columns.')
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps(dict(status='PASS', output=str(args.output),
                         shapes=[v['matrix_shape'] for v in checks],
                         determinants=[v['integer_determinant'] for v in checks]), indent=2))


if __name__ == '__main__':
    main()
