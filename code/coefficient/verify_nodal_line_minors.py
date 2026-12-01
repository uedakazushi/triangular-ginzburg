#!/usr/bin/env python3
"""Exact polynomial minors on T(s)=T_*+s e_0⊗e_0⊗e_0.

Requires sympy and python-flint. Uses polynomial Bareiss elimination over Z[s],
with an exact-remainder assertion at every division. No interpolation is used.
"""
from itertools import combinations, product
from pathlib import Path
from certificate_io import data_path
import argparse
import json
import time
import sympy as sp
from flint import fmpz_poly


def mons(degree):
    return sorted((a for a in product(range(degree+1), repeat=4)
                   if sum(a) == degree), reverse=True)


def bareiss(matrix):
    a = [[x for x in row] for row in matrix]
    sign, previous = 1, fmpz_poly([1])
    n = len(a)
    for k in range(n-1):
        row = next((i for i in range(k,n) if a[i][k]), None)
        if row is None:
            return fmpz_poly()
        if row != k:
            a[row],a[k] = a[k],a[row]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator = a[i][j]*pivot - a[i][k]*a[k][j]
                q,r = divmod(numerator,previous)
                assert not r
                a[i][j] = q
            a[i][k] = fmpz_poly()
        previous = pivot
    return sign*a[-1][-1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('certificate', type=Path, nargs='?', default=data_path('nodal_pbw_strongrank_certificate.json'))
    parser.add_argument('--output', type=Path,
        default=data_path('nodal_line_minors.json'))
    args = parser.parse_args()
    start = time.monotonic()
    cert=json.loads(args.certificate.read_text())
    T={tuple(t['indices_zero_based']):t['coefficient'] for t in cert['tensor']}
    s=sp.Symbol('s'); v=sp.symbols('u0:4')
    T[0,0,0]=T.get((0,0,0),0)+s
    mon5,mon2=mons(5),mons(2)
    results=[]
    for axis in range(3):
        def entry(j,k):
            answer=0
            for i in range(4):
                w=[0,0,0];w[axis]=i;w[(axis+1)%3]=j;w[(axis+2)%3]=k
                answer+=v[i]*T.get(tuple(w),0)
            return answer
        M=sp.Matrix(4,4,entry)
        minors=[sp.Poly(M.extract(rows,cols).det(),*v)
            for rows in combinations(range(4),3)
            for cols in combinations(range(4),3)]
        columns=[]
        for minor in minors:
            for m in mon2:
                q=sp.Poly(minor.as_expr()*sp.prod(x**e for x,e in zip(v,m)),*v)
                column=[]
                for n in mon5:
                    polynomial=sp.Poly(q.coeff_monomial(n),s)
                    assert polynomial.degree()<=1
                    column.append(fmpz_poly([int(polynomial.nth(0)),int(polynomial.nth(1))]))
                columns.append(column)
        record=next(r for r in cert['axes'] if r['axis_zero_based']==axis)
        selected=record['minor_columns_zero_based']
        mat=[[columns[j][i] for j in selected] for i in range(56)]
        determinant=bareiss(mat)
        coeffs=[int(c) for c in determinant.coeffs()]
        expression=sum(c*s**i for i,c in enumerate(coeffs))
        assert coeffs[0]==int(record['minor_determinant_integer'])
        factored=sp.factor(expression)
        result={'axis_zero_based':axis,'degree':int(sp.degree(expression,s)),
            'coefficients_ascending':coeffs,'factorization':str(factored),
            'constant_term':coeffs[0], 'chosen_columns_zero_based':selected}
        results.append(result)
        print(json.dumps({'axis':axis,'factorization':str(factored)},ensure_ascii=False),flush=True)
    out={'status':'PASS','line':'T(s)=T_*+s e_0⊗e_0⊗e_0',
        'method':'Exact Z[s] fraction-free Bareiss with zero remainder checked at every division',
        'axes':results,'seconds':time.monotonic()-start,
        'scope':'The product of these three polynomial minors being nonzero is sufficient for all-degree Ginzburg regularity. Zeros of the chosen minors are not claimed to be nonregular.'}
    args.output.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':'PASS','seconds':out['seconds'],'output':str(args.output)},ensure_ascii=False),flush=True)


if __name__=='__main__':main()
