#!/usr/bin/env python3
"""Refine the nodal line certificate using at most three extra minors per axis.

Exact polynomial Bareiss determinants, and exact rational polynomial Bezout
identities. Requires sympy and python-flint; no root-finding or interpolation.
"""
from itertools import combinations
from pathlib import Path
from certificate_io import data_path
import argparse
import json
import time
import sympy as sp
from flint import fmpz_poly
from verify_nodal_line_minors import mons, bareiss


def pivots_mod(matrix, parameter, prime=101):
    a=[[int(p(parameter)) % prime for p in row] for row in matrix]
    r=0;chosen=[]
    for j in range(len(a[0])):
        row=next((i for i in range(r,len(a)) if a[i][j]),None)
        if row is None:continue
        a[r],a[row]=a[row],a[r]
        inv=pow(a[r][j],-1,prime)
        a[r]=[(x*inv)%prime for x in a[r]]
        for i in range(r+1,len(a)):
            c=a[i][j]
            if c:a[i]=[(x-c*y)%prime for x,y in zip(a[i],a[r])]
        chosen.append(j);r+=1
        if r==len(a):break
    return chosen


def coefficient_strings(poly,s):
    p=sp.Poly(poly,s,domain=sp.QQ)
    if p.is_zero:return ['0']
    return [str(p.nth(i)) for i in range(p.degree()+1)]


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('certificate', type=Path, nargs='?', default=data_path('nodal_pbw_strongrank_certificate.json'))
    parser.add_argument('--output',type=Path,
        default=data_path('nodal_line_refined.json'))
    args=parser.parse_args();started=time.monotonic()
    cert=json.loads(args.certificate.read_text())
    T={tuple(t['indices_zero_based']):t['coefficient'] for t in cert['tensor']}
    s=sp.Symbol('s');u=sp.symbols('u0:4');T[0,0,0]=T.get((0,0,0),0)+s
    mon5,mon2=mons(5),mons(2);axes=[]
    for axis in range(3):
        def entry(j,k):
            answer=0
            for i in range(4):
                w=[0,0,0];w[axis]=i;w[(axis+1)%3]=j;w[(axis+2)%3]=k
                answer+=u[i]*T.get(tuple(w),0)
            return answer
        M=sp.Matrix(4,4,entry)
        minors=[sp.Poly(M.extract(rows,cols).det(),*u)
            for rows in combinations(range(4),3)
            for cols in combinations(range(4),3)]
        columns=[]
        for minor in minors:
            for m in mon2:
                q=sp.Poly(minor.as_expr()*sp.prod(x**e for x,e in zip(u,m)),*u)
                column=[]
                for n in mon5:
                    polynomial=sp.Poly(q.coeff_monomial(n),s)
                    assert polynomial.degree()<=1
                    column.append(fmpz_poly([int(polynomial.nth(0)),int(polynomial.nth(1))]))
                columns.append(column)
        matrix=[[col[i] for col in columns] for i in range(56)]
        original=next(a for a in cert['axes'] if a['axis_zero_based']==axis)
        choices=[(0,original['minor_columns_zero_based'])]
        choices.extend((value,pivots_mod(matrix,value)) for value in [1,2,-1])
        records=[];polynomials=[];bezout=[];g=sp.Integer(0)
        seen=set()
        for value,chosen in choices:
            if len(chosen)!=56 or tuple(chosen) in seen:continue
            seen.add(tuple(chosen))
            determinant=bareiss([[row[j] for j in chosen] for row in matrix])
            p=sp.Poly(sum(int(c)*s**i for i,c in enumerate(determinant.coeffs())),s).as_expr()
            assert p!=0
            a,b,newg=sp.gcdex(g,p,s)
            bezout=[sp.expand(a*v) for v in bezout]+[b]
            polynomials.append(p);g=newg
            records.append({'pivot_selection_parameter':value,
                'chosen_columns_zero_based':chosen,
                'determinant_coefficients_ascending':coefficient_strings(p,s),
                'determinant_factorization':str(sp.factor(p)),
                'gcd_so_far':str(sp.factor(g))})
            print(json.dumps({'axis':axis,'parameter':value,
                'gcd':str(sp.factor(g))},ensure_ascii=False),flush=True)
            if g==1:break
        identity=sp.expand(sum(a*b for a,b in zip(bezout,polynomials))-g)
        assert identity==0
        axes.append({'axis_zero_based':axis,'minors':records,
            'gcd':str(sp.factor(g)),'gcd_coefficients_ascending':coefficient_strings(g,s),
            'bezout_coefficients_ascending':[coefficient_strings(b,s) for b in bezout],
            'bezout_identity_verified':True,'all_parameters_rank56':g==1})
    out={'status':'PASS','line':'T(s)=T_*+s e_0⊗e_0⊗e_0',
        'axes':axes,'all_parameters_strong_contraction':all(a['all_parameters_rank56'] for a in axes),
        'method':'Exact Z[s] Bareiss; exact QQ[s] extended Euclidean identities',
        'scope':'Nonzero computed gcd guarantees maximal rank; a nonconstant gcd of only chosen minors is not a classification of the bad parameters.',
        'seconds':time.monotonic()-started}
    args.output.write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':'PASS','all_parameters':out['all_parameters_strong_contraction'],
        'gcds':[a['gcd'] for a in axes],'seconds':out['seconds']},ensure_ascii=False),flush=True)


if __name__=='__main__':main()
