#!/usr/bin/env python3
"""Exact rank-two geometry of the nodal triangular-potential line.

Requires SymPy >= 1.14.  Everything is over QQ; no interpolation, numerical
root finding, or finite-field sampling is used.  The only theorem imported by
the all-degree conclusion is the finite-rank-two Koszul-filtration theorem.
This script verifies its geometric hypothesis for every parameter on the line.
"""
from itertools import combinations
from pathlib import Path
from certificate_io import data_path
import argparse
import json
import time
import sympy as sp


def coefficient_strings(expression, variable):
    p = sp.Poly(expression, variable, domain=sp.QQ)
    return ['0'] if p.is_zero else [str(p.nth(i)) for i in range(p.degree()+1)]


def bezout_record(first, second, variable):
    aa, bb, gg = sp.gcdex(first, second, variable)
    assert sp.expand(aa*first + bb*second - gg) == 0
    return {
        'gcd_coefficients_ascending': coefficient_strings(gg, variable),
        'first_coefficient_ascending': coefficient_strings(aa, variable),
        'second_coefficient_ascending': coefficient_strings(bb, variable),
        'identity_verified': True,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path,
        default=data_path('line_boundary_certificate.json'))
    args = parser.parse_args()
    started = time.monotonic()
    s, a, b, c, d = sp.symbols('s a b c d')
    u = [a, b, c, d]
    # Zero-based indices.  T_* has fifteen nonzero coefficients.
    tensor = {
        (0,1,2):-1, (0,2,1):1, (0,3,1):-1, (0,3,3):1,
        (1,0,2):1, (1,1,3):1, (1,2,0):1, (1,3,1):1,
        (2,0,1):1, (2,1,0):-1, (2,1,2):-1, (2,2,2):1,
        (3,0,3):-1, (3,1,1):-1, (3,3,0):-1,
    }
    ff = [
        1024*s**7-3632*s**6-6161*s**5+11721*s**4
            +22045*s**3+21701*s**2+11974*s+4387,
        s**5+2*s**4+s**3+4*s**2+1,
        1024*s**5+1088*s**4+1648*s**3-208*s**2+200*s-481,
    ]
    squarefree = [bezout_record(f, sp.diff(f,s), s) for f in ff]
    pairs = []
    for ii, jj in combinations(range(3),2):
        record = bezout_record(ff[ii],ff[jj],s)
        assert record['gcd_coefficients_ascending'] == ['1']
        record['axes'] = [ii,jj]
        pairs.append(record)
    for record in squarefree:
        assert record['gcd_coefficients_ascending'] == ['1']
    axes = []
    for axis in range(3):
        homogeneous = sp.zeros(4)
        for indices, coefficient in tensor.items():
            homogeneous[indices[(axis+1)%3],indices[(axis+2)%3]] += coefficient*u[indices[axis]]
        homogeneous[0,0] += s*a
        minors_h = [sp.expand(homogeneous.extract(rows,cols).det())
            for rows in combinations(range(4),3)
            for cols in combinations(range(4),3)]
        # The three disjoint standard charts cover a=0 in P^3.
        infinity = []
        for chart in range(1,4):
            substitutions = {u[i]:0 for i in range(chart)}
            substitutions[u[chart]] = 1
            polynomials = [sp.expand(p.subs(substitutions)) for p in minors_h]
            assert all(not p.has(s) for p in polynomials)
            variables = u[chart+1:]
            if variables:
                basis = list(sp.groebner(polynomials,*variables,domain=sp.QQ))
                assert basis == [1]
            else:
                assert any(p != 0 for p in polynomials)
                basis = [sp.Integer(1)]
            infinity.append({'chart_variable':str(u[chart]),
                'variables':[str(x) for x in variables],
                'groebner_basis':[str(x) for x in basis],
                'empty':True})
        # Every projective rank<=2 contraction therefore belongs to a=1.
        M = homogeneous.subs(a,1)
        minors = [p.subs(a,1) for p in minors_h]
        G = sp.groebner(minors,b,c,d,s,order='grevlex',domain=sp.QQ)
        assert G.is_zero_dimensional
        H = G.fglm(order='lex')
        expressions = [p.as_expr() for p in H.polys]
        assert len(expressions) == 4
        f = ff[axis]
        assert sp.Poly(expressions[-1],s).monic() == sp.Poly(f,s).monic()
        coordinates = {}
        for variable, polynomial in zip([b,c,d],expressions[:3]):
            assert sp.diff(polynomial,variable) == 1
            coordinates[variable] = sp.expand(variable-polynomial)
            assert not coordinates[variable].has(b,c,d)
        def reduce_poly(expression):
            return sp.rem(expression,f,s)
        def evaluate(expression):
            result = sp.Integer(0)
            for monomial, coefficient in sp.Poly(expression,b,c,d).terms():
                value = coefficient
                for variable, exponent in zip([b,c,d],monomial):
                    for _ in range(exponent):
                        value = reduce_poly(value*coordinates[variable])
                result = reduce_poly(result+value)
            return result
        # Independently substitute the recorded graph into every input minor.
        assert all(evaluate(p)==0 for p in minors)
        # The fixed lower-right 2x2 minor is a unit in QQ[s]/(f).
        lower_block = M.extract([2,3],[2,3])
        rank_two_minor = evaluate(lower_block.det())
        unit = bezout_record(rank_two_minor,f,s)
        assert unit['gcd_coefficients_ascending'] == ['1']
        # Explicit two-dimensional left and right kernels, clearing denominators.
        A = M.extract([0,1],[0,1])
        B = M.extract([0,1],[2,3])
        C = M.extract([2,3],[0,1])
        D = lower_block
        delta = D.det()
        right_kernel = sp.Matrix.vstack(delta*sp.eye(2),-D.adjugate()*C)
        left_kernel = sp.Matrix.hstack(delta*sp.eye(2),-B*D.adjugate())
        evaluated_M = M.applyfunc(evaluate)
        right_kernel = right_kernel.applyfunc(evaluate)
        left_kernel = left_kernel.applyfunc(evaluate)
        assert all(reduce_poly(p)==0 for p in evaluated_M*right_kernel)
        assert all(reduce_poly(p)==0 for p in left_kernel*evaluated_M)
        # The determinant quartic has an ordinary node at this rank-two point.
        determinant = sp.expand(M.det())
        hessian = sp.hessian(determinant,(b,c,d)).applyfunc(evaluate)
        hessian_determinant = reduce_poly(hessian.det())
        hessian_unit = bezout_record(hessian_determinant,f,s)
        assert hessian_unit['gcd_coefficients_ascending'] == ['1']
        # A fixed Jacobian minor witnesses a reduced rank-two point in the fiber.
        jacobian = sp.Matrix(minors).jacobian([b,c,d]).applyfunc(evaluate)
        jacobian_minor = reduce_poly(jacobian.extract([0,1,4],[0,1,2]).det())
        jacobian_unit = bezout_record(jacobian_minor,f,s)
        assert jacobian_unit['gcd_coefficients_ascending'] == ['1']
        record = {
            'axis_zero_based':axis,
            'homogeneous_matrix':[[str(x) for x in row] for row in homogeneous.tolist()],
            'rank_two_parameter_polynomial':str(f),
            'parameter_polynomial_coefficients_ascending':coefficient_strings(f,s),
            'degree':sp.degree(f,s).__int__(),
            'infinity_charts':infinity,
            'groebner_order':'lex b > c > d > s over QQ',
            'groebner_basis':[str(x) for x in expressions],
            'rank_two_point_coordinates':{'a':'1', **{str(x):str(coordinates[x]) for x in [b,c,d]}},
            'all_sixteen_minors_vanish_after_substitution':True,
            'rank_two_minor_rows_zero_based':[2,3],
            'rank_two_minor_columns_zero_based':[2,3],
            'rank_two_minor_mod_f':str(rank_two_minor),
            'rank_two_minor_bezout':unit,
            'right_kernel_columns_mod_f':[[str(x) for x in row] for row in right_kernel.tolist()],
            'left_kernel_rows_mod_f':[[str(x) for x in row] for row in left_kernel.tolist()],
            'kernel_identities_verified':True,
            'determinant_quartic_on_a1':str(determinant),
            'hessian_determinant_mod_f':str(hessian_determinant),
            'hessian_bezout':hessian_unit,
            'rank_two_jacobian_minor_rows_zero_based':[0,1,4],
            'rank_two_jacobian_minor_mod_f':str(jacobian_minor),
            'rank_two_jacobian_minor_bezout':jacobian_unit,
        }
        axes.append(record)
        print(json.dumps({'axis':axis,'number_of_rank_two_parameters':record['degree'],
            'unique_reduced_rank_two_point_per_parameter':True,
            'rank_at_point':2,'ordinary_node':True}),flush=True)
    out = {
        'status':'PASS',
        'line':'T(s)=T_*+s e_0 tensor e_0 tensor e_0',
        'tensor_at_s0':[{'indices_zero_based':list(indices),'coefficient':coefficient}
            for indices,coefficient in sorted(tensor.items())],
        'method':'Exact QQ Groebner bases, FGLM, polynomial remainders and Bezout identities',
        'axes':axes,
        'squarefree_certificates':squarefree,
        'pairwise_coprime_certificates':pairs,
        'total_distinct_rank_two_parameters':17,
        'for_every_parameter':{
            'no_contraction_of_rank_at_most_one':True,
            'rank_two_locus_finite_in_every_direction':True,
            'at_most_one_direction_has_a_rank_two_point':True,
            'at_most_one_rank_two_projective_point_total':True,
        },
        'scope':'The finite-rank-two Koszul-filtration theorem, proved separately, implies Ginzburg regularity for EVERY parameter. The 17 parameters are failures only of the strong rank>=3 condition. No global smoothness or irreducibility of determinant quartics is asserted.',
        'seconds':time.monotonic()-started,
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':'PASS','total_distinct_rank_two_parameters':17,
        'all_parameters_satisfy_new_geometric_hypothesis':True,
        'seconds':out['seconds']},ensure_ascii=False),flush=True)


if __name__ == '__main__':
    main()
