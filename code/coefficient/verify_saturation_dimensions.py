#!/usr/bin/env python3
"""Exact integer Jacobian certificates; Python 3 standard library only.

Rows: tensor coordinates in lexicographic order, zero-based indices.
Columns: axis 0,1,2; matrix units E_ab in lexicographic (a,b) order;
then the lexicographically enumerated basis of the linear family.
No floating point or finite-characteristic rank computation is used.
"""
from itertools import product
from math import gcd
from functools import reduce
from pathlib import Path
from certificate_io import data_path
import json


def echelon_pivots(matrix):
    a=[list(map(int,row)) for row in matrix]
    if not a:return []
    m,n=len(a),len(a[0]);r=0;pivots=[]
    for j in range(n):
        k=next((k for k in range(r,m) if a[k][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r]
        for i in range(r+1,m):
            if not a[i][j]:continue
            g=gcd(a[r][j],a[i][j]);u=a[r][j]//g;v=a[i][j]//g
            a[i][j:]=[u*x-v*y for x,y in zip(a[i][j:],a[r][j:])]
            content=reduce(gcd,(abs(x) for x in a[i][j:]),0)
            if content>1:a[i][j:]=[x//content for x in a[i][j:]]
        pivots.append(j);r+=1
        if r==m:break
    return pivots


def det_bareiss(matrix):
    a=[row[:] for row in matrix];n=len(a);previous=1;sign=1
    for k in range(n-1):
        pivot_row=next((i for i in range(k,n) if a[i][k]),None)
        if pivot_row is None:return 0
        if pivot_row!=k:a[k],a[pivot_row]=a[pivot_row],a[k];sign=-sign
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator=a[i][j]*pivot-a[i][k]*a[k][j]
                assert numerator%previous==0
                a[i][j]=numerator//previous
            a[i][k]=0
        previous=pivot
    return sign*a[-1][-1]


def jacobian(dims,tensor,family):
    words=list(product(*(range(d) for d in dims)));index={w:i for i,w in enumerate(words)}
    cols=[]
    for axis,d in enumerate(dims):
        for a,b in product(range(d),repeat=2):
            col=[0]*len(words)
            for w,c in tensor.items():
                if w[axis]==b:
                    v=list(w);v[axis]=a;col[index[tuple(v)]]+=c
            cols.append(col)
    for basis in family:
        col=[0]*len(words)
        for w,c in basis.items():col[index[w]]=c
        cols.append(col)
    return [[c[i] for c in cols] for i in range(len(words))]


def certificate(name,dims,tensor,family,expected_rank,upper_bound_reason):
    matrix=jacobian(dims,tensor,family)
    columns=echelon_pivots(matrix)
    rows=echelon_pivots([[row[j] for row in matrix] for j in columns])
    assert len(rows)==len(columns)==expected_rank
    minor=[[matrix[i][j] for j in columns] for i in rows]
    determinant=det_bareiss(minor)
    assert determinant
    return dict(name=name,status='PASS',dimensions=dims,
        family_dimension=len(family),jacobian_shape=[len(matrix),len(matrix[0])],
        rank_over_Q=expected_rank,minor_rows_zero_based=rows,
        minor_columns_zero_based=columns,minor_determinant=str(determinant),
        tensor=[dict(indices_zero_based=w,coefficient=c) for w,c in sorted(tensor.items())],
        family_basis=[[[list(w),c] for w,c in sorted(basis.items())] for basis in family],
        geometric_upper_bound_reason=upper_bound_reason,
        scope='Jacobian rank and integer minor only; all-degree regularity and upper dimension bounds are proved in the accompanying Japanese paper.')


def pbw_case(dims,support):
    support=[tuple(i-1 for i in w) for w in support]
    words=list(product(*(range(d) for d in dims)))
    lead={(a,i):min((w[(a+1)%3],w[(a+2)%3]) for w in support if w[a]==i)
          for a in range(3) for i in range(dims[a])}
    allowed=[w for w in words if all((w[(a+1)%3],w[(a+2)%3])>=lead[a,w[a]] for a in range(3))]
    return {w:1 for w in support},[{w:1} for w in allowed]


def main():
    out=[]
    for dims,support,rank in [
        ((3,4,4),[(1,2,4),(1,3,2),(1,4,3),(2,1,4),(2,3,1),(3,1,3),(3,2,2),(3,4,1)],45),
        ((4,4,4),[(1,2,3),(1,3,2),(1,4,4),(2,1,3),(2,3,1),(3,1,2),(3,2,1),(4,1,4),(4,4,1)],63)]:
        T,family=pbw_case(dims,support)
        out.append(certificate('fixed_leading_PBW_'+'_'.join(map(str,dims)),dims,T,family,rank,
          '444: contained in irreducible trilinear discriminant of dimension at most 63. 344: the universal upper bound is supplied by verify_pbw_geometry.py.'))
    T={}
    for i in range(3):
        T[i,i,i]=1
        for w in [(3,i,i),(i,3,i),(i,i,3)]:T[w]=1
    seen=set();family=[]
    for w in product(range(4),repeat=3):
        if w.count(3)>1 or w in seen:continue
        orbit={w,(w[1],w[2],w[0]),(w[2],w[0],w[1])};seen|=orbit
        family.append({v:1 for v in orbit})
    out.append(certificate('cyclic_Ore_444',(4,4,4),T,family,53,
        'Source dimension 68, every fiber has a 15-dimensional orbit of the diagonal parabolic and the scalar action kernel.'))
    result=dict(status='PASS',method='integer row elimination with gcd normalization plus fraction-free Bareiss determinant',cases=out)
    target=data_path('saturation_dimension_certificates.json')
    target.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':'PASS','output':str(target),'certificates':[{'name':r['name'],'rank':r['rank_over_Q'],'minor_determinant':r['minor_determinant']} for r in out]},indent=2))


if __name__=='__main__':main()
