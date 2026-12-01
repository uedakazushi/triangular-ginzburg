#!/usr/bin/env python3
"""Exact plane interpolation inputs for uniform (3,5,6) presentations.

This checks two nonempty open conditions on twelve plane points. It does
not claim that these particular points satisfy every generic condition on
the Ginzburg tensor. The manuscript uses irreducibility and finite open
intersection to obtain simultaneous conditions on all required subsets.
"""
import argparse
import json
from functools import reduce
from pathlib import Path
import sympy as s
from flint import fmpz_mat

POINTS = [(2,7),(6,6),(5,5),(0,5),(1,0),(6,4),
          (4,0),(4,2),(3,3),(0,1),(4,4),(1,7)]
EXPECTED_DETERMINANT = 62497488826242537990521622462549913426208469560800051200000000


def monomials(d):
    return [(i,j,d-i-j) for i in range(d+1) for j in range(d+1-i)]


def primitive(v):
    den = s.ilcm(*[c.q for c in v])
    w = [int(c*den) for c in v]
    divisor = abs(reduce(s.igcd,w))
    return [int(c//divisor) for c in w]


def main():
    x,y,z = s.symbols('x y z')
    def polynomial(v,d):
        return s.Poly(sum(c*x**i*y**j*z**k for c,(i,j,k) in zip(v,monomials(d))),x,y,z)
    evaluation = s.Matrix([[a**i*b**j for i,j,k in monomials(4)] for a,b in POINTS])
    assert evaluation.rank() == 12
    quartics = [polynomial(primitive(v),4) for v in evaluation.nullspace()]
    assert len(quartics) == 3

    rows=[]
    for a,b in POINTS:
        for kind in range(3):
            row=[]
            for i,j,k in monomials(7):
                if kind==0: value=a**i*b**j
                elif kind==1: value=i*a**(i-1)*b**j if i else 0
                else: value=j*a**i*b**(j-1) if j else 0
                row.append(value)
            rows.append(row)
    determinant = int(fmpz_mat(rows).det())
    assert determinant == EXPECTED_DETERMINANT != 0
    assert determinant % 1000003 == 125449

    def syzygies(d):
        products=[s.Poly(p.as_expr()*x**i*y**j*z**k,x,y,z)
                  for p in quartics for i,j,k in monomials(d)]
        matrix=s.Matrix([[p.coeff_monomial(x**i*y**j*z**k) for p in products]
                         for i,j,k in monomials(4+d)])
        return matrix.nullspace()
    assert len(syzygies(1)) == 0
    quadratics=syzygies(2)
    assert len(quadratics) == 2
    columns=[]
    for vector in quadratics:
        coefficients=primitive(vector)
        columns.append([polynomial(coefficients[a*6:(a+1)*6],2) for a in range(3)])
    minors=[s.expand(columns[0][(i+1)%3].as_expr()*columns[1][(i+2)%3].as_expr()
                     -columns[0][(i+2)%3].as_expr()*columns[1][(i+1)%3].as_expr())
            for i in range(3)]
    ratios=[s.cancel(h/f.as_expr()) for h,f in zip(minors,quartics)]
    assert all(r==ratios[0] for r in ratios)
    assert ratios[0] == s.Integer(1312457146099791476112)
    assert s.gcd(s.gcd(quartics[0],quartics[1]),quartics[2]).total_degree()==0
    assert all(f.eval({x:a,y:b,z:1})==0 for f in quartics for a,b in POINTS)
    # Hilbert--Burch: three generators of degree four, two syzygies of
    # degree six, no common curve; the zero scheme has length twelve.
    length=(2*6**2-3*4**2)//2
    assert length==len(POINTS)==12

    b=s.symbols('b', integer=True)
    hb_length=s.expand(((b-3)*(b+1)**2-3*(b-1)**2-(b-5)*b**2)/2)
    excess=s.expand(3*(b*(b+1)/2-2)-(b+4)*(b+3)/2)
    assert hb_length == b*(b+1)/2-3 or s.expand(hb_length-(b*(b+1)/2-3))==0
    assert excess == b**2-2*b-12
    result={
        'status':'PASS','arithmetic':'exact integers and rationals',
        'points_affine':POINTS,
        'monomial_order':'(i,j,d-i-j), increasing i, then increasing j',
        'derivative_row_order':'value, d/dx, d/dy at each listed point',
        'septic_interpolation':{'matrix_shape':[36,36],
            'determinant':str(determinant),'modulus':1000003,'determinant_modulus':125449,
            'kernel_dimension':0},
        'quartic_interpolation':{'evaluation_rank':12,'basis_dimension':3,
            'basis_coefficients':[[int(p.coeff_monomial(x**i*y**j*z**k))
                                   for i,j,k in monomials(4)] for p in quartics],
            'linear_syzygies':0,'quadratic_syzygies':2,
            'hilbert_burch_columns':[[[int(p.coeff_monomial(x**i*y**j*z**k))
                                      for i,j,k in monomials(2)] for p in col] for col in columns],
            'common_minor_factor':str(ratios[0]),'quartic_gcd_degree':0,
            'scheme_length':length},
        'general_b_formulas':{'hilbert_burch_length':str(hb_length),
            'double_point_conditions_minus_form_dimension':str(excess),
            'beta_x_prefix':[1,1,'b-2','2*b-6'],'valid_range':'b >= 5'},
        'scope':'Certifies interpolation inputs and formulas; the uniform theorem uses the written sheaf proof. Does not establish all-degree Koszulity.'}
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    rendered=json.dumps(result,ensure_ascii=False,indent=2)+'\n'
    if args.output: args.output.write_text(rendered,encoding='utf-8')
    else: print(rendered,end='')


if __name__=='__main__':main()
