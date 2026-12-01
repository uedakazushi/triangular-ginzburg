#!/usr/bin/env python3
"""Exact certificates for the two-new-factor annihilator obstruction.

This file is self-contained apart from SymPy.  All arithmetic is over Q.
It checks the free-word identities, the finite old path presentations,
five explicit explicit-example cycles and independent boundary detectors,
and one explicit negative-control cycle.  The uniform all-selector theorem
is the structural argument in the two-factor section of the enlargement manuscript; this script
does not infer an all-degree statement from a truncated Hilbert computation.

No file is written unless --output is supplied; otherwise full JSON is
printed.  The old numerical arrow type is (3,3,6).  The numbers (2,3,5)
are its Sklyanin parameters, not an arrow type.
"""

from collections import defaultdict
from functools import reduce
from itertools import product
from math import gcd, lcm
from pathlib import Path
import argparse
import json

import sympy as S


def clean(p):
    return {w: a for w, a in p.items() if a}


def polynomial(*terms):
    out = defaultdict(int)
    for coefficient, word in terms:
        out[tuple(word)] += coefficient
    return clean(out)


def derivative(p, images):
    out = defaultdict(int)
    for word, coefficient in p.items():
        negative_before = 0
        for i, letter in enumerate(word):
            if letter not in images:
                continue
            sign = -1 if negative_before % 2 else 1
            for replacement, value in images[letter].items():
                out[word[:i] + replacement + word[i+1:]] += sign * coefficient * value
            negative_before += 1
    return clean(out)


def formal_identities():
    differential = {
        'rX': polynomial((1, ('y', 'Z')), (1, ('Y', 'z'))),
        'rY': polynomial((1, ('z', 'X')), (1, ('Z', 'x'))),
        'rZ': polynomial((1, ('x', 'Y')), (1, ('X', 'y'))),
    }
    xi = polynomial((1, ('a', 'rX', 'X', 'b')), (-1, ('a', 'Y', 'rY', 'b')))
    dxi = derivative(xi, differential)
    assert dxi == polynomial((1, ('a', 'y', 'Z', 'X', 'b')),
                             (-1, ('a', 'Y', 'Z', 'x', 'b')))
    qz = polynomial((1, ('z', 'x', 'rX')), (1, ('rY', 'y', 'z')),
                    (-1, ('z', 'rZ', 'z')))
    dqz = derivative(qz, differential)
    assert dqz == polynomial((1, ('z', 'x', 'y', 'Z')),
                             (1, ('Z', 'x', 'y', 'z')))
    assert all(any(word[i:i+2] == ('x', 'y') for i in range(len(word)-1))
               for word in dqz)
    # Every possible contribution with the ordered new generators rX,X
    # comes from differentiating the second reverse generator.  The first
    # contribution has positive middle degree; the second lies in yA.
    hits = []
    for second, terms in differential.items():
        for word, coefficient in terms.items():
            if 'X' not in word:
                continue
            pos = word.index('X')
            left, right = word[:pos], word[pos+1:]
            assert left or right == ('y',)
            hits.append({'second_reverse': second, 'replacement': list(word),
                         'reason_killed': 'positive middle old degree' if left else 'right coefficient in yA'})
    assert len(hits) == 2
    lifted = polynomial((1, ('a', 'rX', 'X', 'b')), (-1, ('a', 'Y', 'rY', 'b')),
                        (-1, ('u', 'Z', 'X', 'b')), (1, ('a', 'Y', 'Z', 'v')))
    lifted_differential = dict(differential)
    lifted_differential['u'] = polynomial((1, ('a', 'y')))
    lifted_differential['v'] = polynomial((1, ('x', 'b')))
    assert derivative(lifted, lifted_differential) == {}
    perturbation = {'u': polynomial((1, ('delta_u',))),
                    'v': polynomial((1, ('delta_v',)))}
    assert derivative(lifted, perturbation) == polynomial(
        (-1, ('delta_u', 'Z', 'X', 'b')), (1, ('a', 'Y', 'Z', 'delta_v')))
    return {'status': 'PASS', 'cycle_differential': 'd[a(rX X-Y rY)b]=ay Z X b-a Y Z xb',
            'xy_zero_differential': 'd[zx rX+rY yz-z rZ z]=zxy Z+Z xyz',
            'boundary_detector_exhaustive_generator_cases': hits,
            'annihilator_tensor_internal_weight_shift': 3,
            'lifted_cycle_identity': 'd0[a(rX X-Y rY)b-u Z X b+a Y Z v]=0 when d0u=ay and d0v=xb',
            'first_transgression_formula': '-delta(u) Z X b+a Y Z delta(v)',
            'first_transgression_rank': 'not computed'}


def old_presentations():
    off = [(i, j) for i in range(3) for j in range(3) if i != j]
    tensor = {}
    for k, (i, j) in enumerate(off):
        h = 3-i-j
        tensor[i, j, k] = 5
        tensor[h, h, k] = -2 if (i, j) in [(1, 2), (2, 0), (0, 1)] else -3
    rxy = S.zeros(9, 6)
    ryz = S.zeros(18, 3)
    for (i, j, k), value in tensor.items():
        rxy[3*i+j, k] = value
        ryz[6*j+k, i] = value
    quotient_xy = S.zeros(3, 9)
    quotient_xy[0, 0] = 5
    quotient_xy[0, 5] = 2
    quotient_xy[0, 7] = 3
    quotient_xy[1, 4] = 5
    quotient_xy[1, 6] = 2
    quotient_xy[1, 2] = 3
    quotient_xy[2, 8] = 5
    quotient_xy[2, 1] = 2
    quotient_xy[2, 3] = 3
    assert quotient_xy*rxy == S.zeros(3, 6)
    assert rxy.rank() == 6 and quotient_xy.rank() == 3 and ryz.rank() == 3
    # All degree-three relations in the old 0 -> 0 path space: R_XY Z + X R_YZ.
    columns = []
    for relation, suffix in product(range(6), repeat=2):
        column = S.zeros(54, 1)
        for i, j in product(range(3), repeat=2):
            column[(3*i+j)*6+suffix] = rxy[3*i+j, relation]
        columns.append(column)
    for prefix, relation in product(range(3), repeat=2):
        column = S.zeros(54, 1)
        for j, k in product(range(3), range(6)):
            column[(3*prefix+j)*6+k] = ryz[6*j+k, relation]
        columns.append(column)
    rxyz = S.Matrix.hstack(*columns)
    assert rxyz.shape == (54, 45) and rxyz.rank() == 44
    qxyz = S.Matrix.hstack(*rxyz.T.nullspace()).T
    assert qxyz.shape == (10, 54) and qxyz*rxyz == S.zeros(10, 45)
    return tensor, off, rxy, ryz, quotient_xy, rxyz, qxyz


def primitive_column(column):
    denominator = lcm(*(int(value.q) for value in column))
    integers = [int(value*denominator) for value in column]
    common = reduce(gcd, (abs(value) for value in integers))
    integers = [value//common for value in integers]
    if next(value for value in integers if value) < 0:
        integers = [-value for value in integers]
    return S.Matrix(integers)


def rational_matrix(matrix):
    return [[str(value) for value in row] for row in matrix.tolist()]


def sparse_yz(column, off):
    return [{'coefficient': int(column[6*j+k]), 'old_word': ['y'+str(j), 'z'+str(off[k])]} 
            for j, k in product(range(3), range(6)) if column[6*j+k]]


def old_word_choices(start, length):
    if length == 0:
        return [()]
    letters = [('x'+str(i)) for i in range(3)] if start == 0 else (
              [('y'+str(i)) for i in range(3)] if start == 1 else
              [('z'+str(i)) for i in range(6)])
    return [(letter,)+tail for letter in letters
            for tail in old_word_choices((start+1) % 3, length-1)]


def numeric_differential(x, y, z):
    return {
        'rX': polynomial(*[(int(y[j]), ('y'+str(j), 'Z')) for j in range(3)],
                         *[(int(z[k]), ('Y', 'z'+str(k))) for k in range(6)]),
        'rY': polynomial(*[(int(z[k]), ('z'+str(k), 'X')) for k in range(6)],
                         *[(int(x[i]), ('Z', 'x'+str(i))) for i in range(3)]),
        'rZ': polynomial(*[(int(x[i]), ('x'+str(i), 'Y')) for i in range(3)],
                         *[(int(y[j]), ('X', 'y'+str(j))) for j in range(3)]),
    }


def boundary_check(x, y, z, beta, right_old_length):
    """Check the detector on EVERY raw degree -2 word of the target weight.

    The detector is alpha=(1,0,0) on its left old X coefficient and beta
    on its right old Y or YZ coefficient.  It keeps rX,X and an empty
    middle old word.  Since beta kills all old relations in its target,
    it descends to the quotient old algebra.
    """
    differential = numeric_differential(x, y, z)
    old_total = right_old_length
    new_letters = {'X', 'Y', 'Z', 'rX', 'rY', 'rZ'}
    reverse_at_start = {0: 'rZ', 1: 'rX', 2: 'rY'}
    count = 0
    final_vertex = (old_total-2) % 3
    for left_len in range(old_total+1):
        for middle_len in range(old_total-left_len+1):
            right_len = old_total-left_len-middle_len
            first_start = left_len % 3
            first_end = (first_start-1) % 3
            second_start = (first_end+middle_len) % 3
            second_end = (second_start-1) % 3
            assert (second_end+right_len) % 3 == final_vertex
            for left, middle, right in product(old_word_choices(0, left_len),
                                               old_word_choices(first_end, middle_len),
                                               old_word_choices(second_end, right_len)):
                word = left+(reverse_at_start[first_start],)+middle+(reverse_at_start[second_start],)+right
                image = derivative({word: 1}, differential)
                values = S.zeros(beta.rows, 1)
                for target, coefficient in image.items():
                    positions = [i for i, letter in enumerate(target) if letter in new_letters]
                    assert len(positions) == 2
                    a, b = positions
                    if [target[a], target[b]] != ['rX', 'X'] or b != a+1:
                        continue
                    prefix, suffix = target[:a], target[b+1:]
                    if prefix != ('x0',) or len(suffix) != right_old_length:
                        continue
                    assert suffix[0].startswith('y')
                    j = int(suffix[0][1:])
                    if right_old_length == 1:
                        index = j
                    else:
                        assert right_old_length == 2 and suffix[1].startswith('z')
                        index = 6*j+int(suffix[1][1:])
                    values += coefficient*beta[:, index]
                assert values == S.zeros(beta.rows, 1)
                count += 1
    return {'all_raw_degree_minus_two_basis_words': count,
            'number_of_detectors': beta.rows, 'all_boundary_pairings_zero': True,
            'internal_weight': old_total+4, 'endpoints': [0, final_vertex]}


def example_certificate(data):
    tensor, off, rxy, ryz, quotient_xy, rxyz, qxyz = data
    x, y, z = S.Matrix([1, 2, 3]), S.Matrix([2, 3, 5]), S.Matrix([1, 2, 3, 5, 7, 11])
    a = S.Matrix([1, -1, 0])
    ay = S.Matrix(9, 1, list(a*y.T))
    assert quotient_xy*ay == S.zeros(3, 1)
    assert rxy.row_join(ay).rank() == 6
    n = S.zeros(3, 3)
    for h, j, i in product(range(3), repeat=3):
        n[h, j] += quotient_xy[h, 3*i+j]*x[i]
    assert n == S.Matrix([[5, 9, 4], [6, 10, 3], [6, 2, 15]]) and n.det() == -120
    assert n*y == S.Matrix([57, 57, 93])
    cx = S.zeros(54, 18)
    for i, j, k in product(range(3), range(3), range(6)):
        cx[(3*i+j)*6+k, 6*j+k] = x[i]
    assert qxyz*cx*ryz == S.zeros(10, 3)
    assert (qxyz*cx).rank() == 10
    quotient_pivots = ryz.T.rref()[1]
    free = [i for i in range(18) if i not in quotient_pivots]
    assert len(free) == 15
    assert len((qxyz*cx[:, free]).nullspace()) == 5
    # Small integral representatives are obtained from the ordinary
    # Sklyanin identity s^T L=0: c=N^{-1} L(s)e_h s_l.  Express each
    # quadratic coefficient c_j in the old Z basis.  This only chooses
    # convenient representatives; every asserted old relation is also
    # checked below against the full raw old degree-three presentation.
    r2, f2 = S.zeros(9, 3), S.zeros(9, 6)
    for h, i, j in product(range(3), repeat=3):
        r2[3*i+j, h] = quotient_xy[h, 3*j+i]
    for k, (i, j) in enumerate(off):
        f2[3*j+i, k] = S.Rational(1, 5)
    qz = r2.row_join(f2).inv()[3:9, :]
    n_inverse = n.inv()
    columns = []
    chosen_generators = []
    current = ryz
    for h, ell in product(range(3), repeat=2):
        lift = S.zeros(18, 1)
        for j in range(3):
            coefficient = S.zeros(9, 1)
            for r, t in product(range(3), repeat=2):
                coefficient[3*t+ell] += n_inverse[j, r]*quotient_xy[t, 3*r+h]
            lift[6*j:6*j+6, 0] = qz*coefficient
        lift = primitive_column(lift)
        assert qxyz*cx*lift == S.zeros(10, 1)
        if current.row_join(lift).rank() > current.rank():
            columns.append(lift)
            chosen_generators.append([h, ell])
            current = current.row_join(lift)
    assert len(columns) == 5
    basis = S.Matrix.hstack(*columns)
    assert qxyz*cx*basis == S.zeros(10, 5)
    assert rxyz.row_join(cx*basis).rank() == 44
    yz = S.zeros(18, 6)
    for j, k in product(range(3), range(6)):
        yz[6*j+k, k] = y[j]
    total = S.Matrix.hstack(ryz, yz, basis)
    assert total.rank() == 14
    rows = list(total.T.rref()[1])
    left_inverse = S.zeros(14, 18)
    inverse = total[rows, :].inv()
    for index, column_index in enumerate(rows):
        left_inverse[:, column_index] = inverse[:, index]
    assert left_inverse*total == S.eye(14)
    beta = left_inverse[9:14, :]
    assert beta*ryz == S.zeros(5, 3)
    assert beta*yz == S.zeros(5, 6)
    assert beta*basis == S.eye(5)
    # alpha=(1,0,0) evaluates a to one.  The five pairings on Xi(a,b_j)
    # are therefore exactly the identity matrix.
    assert a[0] == 1
    boundary = boundary_check(x, y, z, beta, 2)
    return {'status': 'PASS', 'selectors': {'x': list(map(int, x)), 'y': list(map(int, y)), 'z': list(map(int, z))},
            'left_kernel_vector_a': list(map(int, a)), 'a_times_y_zero_mod_old_relations': True,
            'm_x_matrix': rational_matrix(n), 'm_x_determinant': int(n.det()),
            'xy_coordinates_in_D_basis': list(map(int, n*y)),
            'old_YZ_relation_rank': 3, 'old_XYZ_relation_matrix_shape': list(rxyz.shape),
            'old_XYZ_relation_rank': 44, 'x_times_YZ_quotient_map_rank': 10,
            'kernel_dimension_in_A_YZ': 5,
            'small_basis_from_Sklyanin_syzygies_N_inverse_L_e_h_s_l': chosen_generators,
            'old_YZ_word_order': [['y'+str(j), 'z'+str(off[k])] for j, k in product(range(3), range(6))],
            'five_right_kernel_vectors_b': [sparse_yz(basis[:, i], off) for i in range(5)],
            'right_kernel_basis_matrix': rational_matrix(basis),
            'dual_detector_beta': rational_matrix(beta),
            'detector_beta_R_YZ_zero': True, 'detector_beta_yZ_zero': True,
            'detector_beta_B_identity_5': True, 'boundary_check': boundary,
            'conclusion': {'new_count': 2, 'cohomological_degree': -1, 'internal_weight': 6,
                           'endpoints': [0, 0], 'independent_classes_lower_bound': 5},
            'scope': 'An explicit lower bound; no claim that weight six is the smallest obstruction weight.'}


def control_certificate(data):
    _, _, rxy, _, quotient_xy, _, _ = data
    x = S.Matrix([2, 3, 5])
    y = x.copy()
    z = S.Matrix([1, 2, 3, 5, 7, 11])
    a, b = S.Matrix([1, -1, 0]), S.Matrix([351, -196, -95])
    ay = S.Matrix(9, 1, list(a*y.T))
    xb = S.Matrix(9, 1, list(x*b.T))
    assert quotient_xy*ay == S.zeros(3, 1) and quotient_xy*xb == S.zeros(3, 1)
    assert rxy.row_join(ay).row_join(xb).rank() == 6
    xy = quotient_xy*S.Matrix(9, 1, list(x*y.T))
    assert xy == S.Matrix([95, 95, 155])
    assert S.Matrix.hstack(y, b).rank() == 2
    beta = S.Matrix([[S.Rational(3, 1445), S.Rational(-2, 1445), 0]])
    assert beta*y == S.zeros(1, 1) and beta*b == S.ones(1, 1)
    hesse = lambda v: 3*sum(value**3 for value in v)-16*v[0]*v[1]*v[2]
    assert hesse(x) == hesse(y) == 0
    boundary = boundary_check(x, y, z, beta, 1)
    return {'status': 'PASS', 'selectors': {'x': list(map(int, x)), 'y': list(map(int, y)), 'z': list(map(int, z))},
            'a': list(map(int, a)), 'b': list(map(int, b)),
            'a_y_and_x_b_zero_mod_old_relations': True,
            'xy_coordinates_in_D_basis': list(map(int, xy)),
            'Hesse_value_for_each_selector': 0,
            'dual_detector_beta': rational_matrix(beta), 'boundary_check': boundary,
            'conclusion': {'new_count': 2, 'cohomological_degree': -1, 'internal_weight': 5,
                           'endpoints': [0, 2], 'independent_classes_lower_bound': 1},
            'scope': 'Locates a two-factor obstruction in the explicit negative control; no minimal-weight claim.'}


def dimension_certificate():
    t = S.symbols('t')
    u = t**3
    h = S.Matrix([[1+7*u+u*u, 3*t*(1+5*u), 3*t*t*(1+2*u)],
                  [3*t*t*(5+u), 1+34*u+u*u, 3*t*(1+5*u)],
                  [3*t*(2+u), 3*t*t*(5+u), 1+7*u+u*u]])/(1-u)**3
    dim = lambda i, j, n: int(S.series(h[i, j], t, 0, n+1).removeO().coeff(t, n))
    values = [dim(2, 1, 2), dim(2, 2, 3), dim(1, 0, 2), dim(0, 0, 3)]
    assert values == [15, 10, 15, 10]
    return {'status': 'PASS', 'source': 'The all-degree old Hilbert matrix proved in the enlargement manuscript.',
            'right_multiplication_by_y': {'source_endpoints': [2, 1], 'source_degree': 2,
                                          'source_dimension': 15, 'target_endpoints': [2, 2],
                                          'target_degree': 3, 'target_dimension': 10, 'kernel_dimension_lower_bound': 5},
            'left_multiplication_by_x': {'source_endpoints': [1, 0], 'source_degree': 2,
                                        'source_dimension': 15, 'target_endpoints': [0, 0],
                                        'target_degree': 3, 'target_dimension': 10, 'kernel_dimension_lower_bound': 5},
            'all_nonzero_selectors_with_xy_nonzero': {'new_count': 2, 'cohomological_degree': -1,
                                                     'internal_weight': 7, 'endpoints': [2, 0],
                                                     'independent_classes_lower_bound': 25},
            'xy_zero_case': {'new_count': 1, 'cohomological_degree': -1, 'internal_weight': 4,
                             'endpoints': [2, 0], 'explicit_cycle': 'zx rX+rY yz-z rZ z'},
            'scope': 'The uniform result also uses the proved corner-domain injectivity and the all-degree boundary detector; it is not a numerical extrapolation.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    data = old_presentations()
    result = {'status': 'PASS', 'field': 'Q', 'old_numerical_arrow_type': [3, 3, 6],
              'old_Sklyanin_parameters': [2, 3, 5],
              'formal_identities_and_detector': formal_identities(),
              'explicit_example': example_certificate(data),
              'negative_control': control_certificate(data),
              'uniform_dimension_certificate': dimension_certificate(),
              'theorem_scope': 'For this fixed old tensor, the square-zero algebra B is non-Koszul for every nonzero selector triple. For xy nonzero, Tor_1^A(M,M) contains K_y tensor_k L_x with weight shift three. This does not imply nonregularity of the original enlarged potential W+.',
              'structural_inputs': ['regularity and the all-degree Hilbert matrix of the old A',
                                          'the old corner is built from the domain S(3,2,5), including compatible-path injectivity',
                                          'the cobar base-change quasi-isomorphism to T_A(P)',
                                          'P is injective for every nonzero selector triple with xy nonzero']}
    text = json.dumps(result, ensure_ascii=False, indent=2)+'\n'
    if args.output:
        args.output.write_text(text, encoding='utf-8')
    else:
        print(text, end='')


if __name__ == '__main__':
    main()
