"""Exact finite-degree quotients of triangular Jacobian algebras.

With p=None the coefficient field is Q; otherwise p is a prime modulus.
The dimensions alone certify no vanishing beyond the computed degree.
"""
from itertools import product
from fractions import Fraction

def relations(dimensions, tensor, p):
    result = []
    for d in range(3):
        rels = []
        # Relations of type d,(d+1)%3 are derivatives in type (d+2)%3.
        for k in range(dimensions[(d + 2) % 3]):
            row = {}
            for triple, value in tensor.items():
                if triple[(d + 2) % 3] == k:
                    pair = (triple[d], triple[(d + 1) % 3])
                    row[pair] = value % p if p else Fraction(value)
            rels.append(row)
        result.append(rels)
    return result


def quotient(rows, ncols, p):
    echelon = {}
    for original in rows:
        row = {k: (v % p if p else Fraction(v)) for k, v in original.items()
               if (v % p if p else v)}
        while row:
            pivot = min(row)
            if pivot in echelon:
                scale = row[pivot]
                for j, val in echelon[pivot].items():
                    value = row.get(j, 0) - scale * val
                    row[j] = value % p if p else value
                    if not row[j]:
                        del row[j]
            else:
                inv = pow(row[pivot], -1, p) if p else 1 / row[pivot]
                echelon[pivot] = {j: (val * inv % p if p else val * inv)
                                  for j, val in row.items()}
                break
    free = [j for j in range(ncols) if j not in echelon]
    freemap = {j: k for k, j in enumerate(free)}
    normal = [None] * ncols
    for j in reversed(range(ncols)):
        if j in freemap:
            normal[j] = {freemap[j]: 1}
        else:
            row = {}
            for k, coefficient in echelon[j].items():
                if k == j:
                    continue
                for l, value in normal[k].items():
                    new_value = row.get(l, 0) - coefficient * value
                    row[l] = new_value % p if p else new_value
                    if not row[l]:
                        del row[l]
            normal[j] = row
    return free, normal


def hilbert(dimensions, tensor, max_degree, p=1000003):
    rels = relations(dimensions, tensor, p)
    all_dims = [[1, 1, 1], list(dimensions)]
    # multiplications[n][start][u * last_arrow_count + arrow] represents
    # appending one arrow to degree n-1 basis word u at start.
    multiplications = [None,
        [[{j: 1} for j in range(dimensions[i])] for i in range(3)]]
    for n in range(2, max_degree + 1):
        next_dims = []
        next_mult = []
        for start in range(3):
            first_type = (start + n - 2) % 3
            second_type = (first_type + 1) % 3
            first_count = dimensions[first_type]
            second_count = dimensions[second_type]
            prev_mult = multiplications[n - 1][start]
            rows = []
            for u in range(all_dims[n - 2][start]):
                for relation in rels[first_type]:
                    row = {}
                    for (x, y), coefficient in relation.items():
                        for v, value in prev_mult[u * first_count + x].items():
                            column = v * second_count + y
                            new_value = row.get(column, 0) + coefficient * value
                            row[column] = new_value % p if p else new_value
                    rows.append(row)
            ncols = all_dims[n - 1][start] * second_count
            free, normal = quotient(rows, ncols, p)
            next_dims.append(len(free))
            next_mult.append(normal)
        all_dims.append(next_dims)
        multiplications.append(next_mult)
    return all_dims


def forced(dimensions, max_degree):
    a, b, c = dimensions
    M = [[0, a, 0], [0, 0, b], [c, 0, 0]]
    MT = [list(row) for row in zip(*M)]
    matrices = [[[int(i == j) for j in range(3)] for i in range(3)]]
    for n in range(1, max_degree + 1):
        H = [[0] * 3 for i in range(3)]
        for i, j in product(range(3), repeat=2):
            H[i][j] = sum(M[i][k] * matrices[n - 1][k][j] for k in range(3))
            if n >= 2:
                H[i][j] -= sum(MT[i][k] * matrices[n - 2][k][j] for k in range(3))
            if n >= 3:
                H[i][j] += matrices[n - 3][i][j]
        matrices.append(H)
    return [[H[i][(i + n) % 3] for i in range(3)] for n, H in enumerate(matrices)]

