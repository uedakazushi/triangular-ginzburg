#!/usr/bin/env python3
"""Verify a 15-term PBW tensor with strong contractions and one nodal point.

Requires contraction_certificate.py alongside this file, or on PYTHONPATH.
Both files use Python's standard library only.  Every determinant below is
computed exactly over the integers.  No critical-point uniqueness is claimed.
"""
from itertools import product
from pathlib import Path
from certificate_io import data_path
import json
from contraction_certificate import certify,macaulay


def det(a):
    a=[r[:] for r in a];n=len(a);prev=1;sgn=1
    for k in range(n-1):
        i=next((i for i in range(k,n) if a[i][k]),None)
        if i is None:return 0
        if i!=k:a[k],a[i]=a[i],a[k];sgn=-sgn
        p=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                x=a[i][j]*p-a[i][k]*a[k][j]
                assert x%prev==0;a[i][j]=x//prev
            a[i][k]=0
        prev=p
    return sgn*a[-1][-1]


def main():
    # Dictionary displayed in one-based indices for comparison with the paper.
    one={(1,2,3):-1,(1,3,2):1,(1,4,2):-1,(1,4,4):1,
         (2,1,3):1,(2,2,4):1,(2,3,1):1,(2,4,2):1,
         (3,1,2):1,(3,2,1):-1,(3,2,3):-1,(3,3,3):1,
         (4,1,4):-1,(4,2,2):-1,(4,4,1):-1}
    T={tuple(i-1 for i in w):c for w,c in one.items()}
    P=[(0,1,2),(0,2,1),(0,3,3),(1,0,2),(1,2,0),
       (2,0,1),(2,1,0),(3,0,3),(3,3,0)]
    lead={(a,i):min((w[(a+1)%3],w[(a+2)%3])
          for w in P if w[a]==i) for a in range(3) for i in range(4)}
    L=[w for w in product(range(4),repeat=3) if all(
       (w[(a+1)%3],w[(a+2)%3])>=lead[a,w[a]] for a in range(3))]
    assert len(L)==45 and all(w in L for w in T)
    assert all(T.get(w,0)!=0 for w in P)
    assert all(w.count(0)<=1 for w in T)
    result=certify(T)
    determinants=[]
    for axis in result['axes']:
        M,_=macaulay(T,axis['axis_zero_based'])
        columns=axis['minor_columns_zero_based']
        d=det([[row[j] for j in columns] for row in M])
        assert d and d%101==axis['minor_determinant_mod_prime']
        axis['minor_determinant_integer']=str(d);determinants.append(d)
    assert determinants==[4387,1,-481]
    local=[(a,i) for a in range(3) for i in range(1,4)];H=[]
    for a,i in local:
        row=[]
        for b,j in local:
            if a==b:row.append(0);continue
            w=[0,0,0];w[a]=i;w[b]=j;row.append(T.get(tuple(w),0))
        H.append(row)
    hdet=det(H);assert hdet==-8
    result.update({
      'pbw_allowed_support_membership':True,
      'all_pbw_pivots_nonzero':True,
      'local_singularity':{
         'critical_point':'([e1],[e1],[e1])',
         'Hessian_variable_order':'x2,x3,x4,y2,y3,y4,z2,z3,z4',
         'Hessian':H,'Hessian_determinant':hdet,
         'claim':'Nondegenerate Hessian at this critical point; no assertion of uniqueness of critical point or smoothness of the global discriminant.'}})
    output=data_path('nodal_pbw_strongrank_certificate.json')
    output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':'PASS','support_size':15,
        'M5_determinants':determinants,'Hessian_determinant':hdet,
        'certificate':str(output)},indent=2))

if __name__=='__main__':main()
