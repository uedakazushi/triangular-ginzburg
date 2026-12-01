#!/usr/bin/env python3
"""Exact finite-complex certificate for the universal (3,3,4) obstruction.

All arithmetic is integral/rational. This is a certificate for the displayed
weight-five complex, not a test for all-degree Ginzburg regularity.

The tensor has coefficients T[0,1,0]=T[0,2,1]=T[1,0,2]=T[1,2,3]=1,
T[2,0,k]=1 and T[2,1,k]=(2,3,5,7)[k], with all other entries zero.
Paths multiply from left to right. The differential is the graded derivation
d(a*)=partial_a W, d(t_v)=sum_out a a* - sum_in a* a.
"""
from __future__ import annotations

import json
from functools import lru_cache
from itertools import product

from sympy import ZZ
from sympy.polys.matrices import DomainMatrix


SIZES = (3, 3, 4)
PARAMETERS = (2, 3, 5, 7)


def main():
    # generator = (kind, vertex, arrow index); a and a* indexed by the
    # source of the corresponding ORIGINAL arrow.
    generators = []
    source, target, weight, degree = {}, {}, {}, {}
    for vertex, size in enumerate(SIZES):
        for i in range(size):
            a = ("a", vertex, i)
            ast = ("r", vertex, i)
            for g, s, t, w, d in (
                (a, vertex, (vertex + 1) % 3, 1, 0),
                (ast, (vertex + 1) % 3, vertex, 2, -1),
            ):
                generators.append(g)
                source[g], target[g], weight[g], degree[g] = s, t, w, d
        loop = ("t", vertex, 0)
        generators.append(loop)
        source[loop] = target[loop] = vertex
        weight[loop], degree[loop] = 3, -2

    tensor = {}
    for i, j, k in ((0, 1, 0), (0, 2, 1), (1, 0, 2), (1, 2, 3)):
        tensor[i, j, k] = 1
    for k in range(4):
        tensor[2, 0, k] = 1
        tensor[2, 1, k] = PARAMETERS[k]

    dg = {g: {} for g in generators}
    for (i, j, k), coefficient in tensor.items():
        cycle = (("a", 0, i), ("a", 1, j), ("a", 2, k))
        for pos in range(3):
            ast = ("r", cycle[pos][1], cycle[pos][2])
            path = cycle[pos + 1:] + cycle[:pos]
            dg[ast][path] = dg[ast].get(path, 0) + coefficient
    for vertex, size in enumerate(SIZES):
        for i in range(size):
            a, ast = ("a", vertex, i), ("r", vertex, i)
            dg[("t", vertex, 0)][(a, ast)] = 1
            dg[("t", (vertex + 1) % 3, 0)][(ast, a)] = -1

    @lru_cache(None)
    def paths(start, finish, total_weight):
        if total_weight == 0:
            return ((),) if start == finish else ()
        answer = []
        for g in generators:
            if source[g] == start and weight[g] <= total_weight:
                answer.extend((g,) + tail for tail in paths(
                    target[g], finish, total_weight - weight[g]))
        return tuple(answer)

    def differential(path):
        result = {}
        preceding_degree = 0
        for position, g in enumerate(path):
            sign = -1 if preceding_degree % 2 else 1
            for replacement, coefficient in dg[g].items():
                p = path[:position] + replacement + path[position + 1:]
                result[p] = result.get(p, 0) + sign * coefficient
            preceding_degree += degree[g]
        return {p: c for p, c in result.items() if c}

    all_paths = paths(0, 2, 5)
    bases = {d: tuple(p for p in all_paths if sum(degree[g] for g in p) == d)
             for d in range(-3, 1)}
    dimensions = {d: len(b) for d, b in bases.items()}
    assert dimensions == {-3: 8, -2: 163, -1: 450, 0: 324}
    maps = {}
    for d in range(-3, 0):
        index = {p: i for i, p in enumerate(bases[d + 1])}
        rows = {}
        for j, path in enumerate(bases[d]):
            for image, coefficient in differential(path).items():
                rows.setdefault(index[image], {})[j] = ZZ(coefficient)
        maps[d] = DomainMatrix(rows, (len(bases[d + 1]), len(bases[d])), ZZ)
    assert (maps[-2] * maps[-3]).is_zero_matrix
    assert (maps[-1] * maps[-2]).is_zero_matrix
    ranks = {d: int(maps[d].convert_to(ZZ.get_field()).rank())
             for d in range(-3, 0)}
    assert ranks == {-3: 8, -2: 155, -1: 294}
    homology = {d: dimensions[d] - ranks.get(d, 0) - ranks.get(d - 1, 0)
                for d in range(-3, 1)}
    assert homology == {-3: 0, -2: 0, -1: 1, 0: 30}
    print(json.dumps({
        "status": "PASS",
        "coefficient_field": "QQ",
        "tensor_parameters": list(PARAMETERS),
        "vertices": [0, 2],
        "weight": 5,
        "chain_dimensions": dimensions,
        "differential_ranks": ranks,
        "homology_dimensions": homology,
        "differential_squared_zero": True,
        "interpretation": "Exact single-fiber ranks; generic statements additionally use the geometric lower bound and semicontinuity.",
    }, indent=2))


if __name__ == "__main__":
    main()
