#!/usr/bin/env python3
"""Exact certificates for the fixed (3,4,4) PBW saturation, stdlib only.

No numerical sampling is used.  The upper bound is an identity of sparse
symbolic columns whose entries are distinct tensor coordinate variables.
The lower bound and the Hessian determinant are checked by integer arithmetic.
Indices in machine-readable certificates are zero based unless stated.
"""
from itertools import product
from math import gcd
from functools import reduce
from pathlib import Path
from certificate_io import data_path
import json

DIMS=(3,4,4)
SUPPORT_ONE=[(1,2,4),(1,3,2),(1,4,3),(2,1,4),(2,3,1),(3,1,3),(3,2,2),(3,4,1)]
SUPPORT=[tuple(i-1 for i in w) for w in SUPPORT_ONE]
WORDS=list(product(*(range(d) for d in DIMS)))


def pivots(a):
    a=[list(map(int,r)) for r in a]
    if not a:return []
    m,n=len(a),len(a[0]);r=0;ans=[]
    for j in range(n):
        k=next((k for k in range(r,m) if a[k][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r]
        for i in range(r+1,m):
            if not a[i][j]:continue
            g=gcd(a[r][j],a[i][j]);u=a[r][j]//g;v=a[i][j]//g
            a[i][j:]=[u*x-v*y for x,y in zip(a[i][j:],a[r][j:])]
            c=reduce(gcd,(abs(x) for x in a[i][j:]),0)
            if c>1:a[i][j:]=[x//c for x in a[i][j:]]
        ans.append(j);r+=1
        if r==m:break
    return ans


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
                assert x%prev==0
                a[i][j]=x//prev
            a[i][k]=0
        prev=p
    return sgn*a[-1][-1]


def allowed_support():
    lead={(a,i):min((w[(a+1)%3],w[(a+2)%3])
            for w in SUPPORT if w[a]==i)
            for a in range(3) for i in range(DIMS[a])}
    return [w for w in WORDS if all(
        (w[(a+1)%3],w[(a+2)%3])>=lead[a,w[a]] for a in range(3))]


def symbolic_projection(allowed):
    L=set(allowed);outside=[w for w in WORDS if w not in L];cols=[]
    for a,d in enumerate(DIMS):
        for p,q in product(range(d),repeat=2):
            col={}
            for w in outside:
                v=list(w);v[a]=q;v=tuple(v)
                if w[a]==p and v in L:col[w]=v
            cols.append(((a,p,q),col))
    return outside,cols


def numerical_jacobian(tensor,allowed):
    idx={w:i for i,w in enumerate(WORDS)};cols=[]
    for a,d in enumerate(DIMS):
        for p,q in product(range(d),repeat=2):
            col=[0]*len(WORDS)
            for w,c in tensor.items():
                if w[a]==q:
                    v=list(w);v[a]=p;col[idx[tuple(v)]]+=c
            cols.append(col)
    for w in allowed:
        col=[0]*len(WORDS);col[idx[w]]=1;cols.append(col)
    return [[col[i] for col in cols] for i in range(len(WORDS))]


def critical_hessian(tensor):
    local=[(a,i) for a,d in enumerate(DIMS) for i in range(1,d)]
    H=[]
    for a,i in local:
        row=[]
        for b,j in local:
            if a==b:row.append(0);continue
            w=[0,0,0];w[a]=i;w[b]=j;row.append(tensor.get(tuple(w),0))
        H.append(row)
    return local,H


def main():
    allowed=allowed_support();assert len(allowed)==29
    outside,cols=symbolic_projection(allowed)
    zero=[label for label,col in cols if not col]
    nonzero=[(label,col) for label,col in cols if col]
    assert len(zero)==24 and len(nonzero)==17
    named=dict(cols)
    cY=named[(1,2,3)] # E^Y_(3,4), one-based matrix unit.
    cZ=named[(2,2,1)] # E^Z_(3,2).
    assert cY=={(0,2,2):(0,3,2)} # T143 e133.
    assert cZ=={(0,2,2):(0,2,1)} # T132 e133.
    # Twenty-four columns vanish, and two of the remaining seventeen lie
    # in a common coordinate line. This gives rank <= 16 identically,
    # including boundary points where one/both coefficients vanish.
    projected_upper=17-1
    jacobian_upper=len(allowed)+projected_upper
    assert jacobian_upper==45
    T0={w:1 for w in SUPPORT};M=numerical_jacobian(T0,allowed)
    cc=pivots(M);rr=pivots([[r[j] for r in M] for j in cc])
    assert len(cc)==len(rr)==45
    minor=[[M[i][j] for j in cc] for i in rr]
    minor_det=det(minor);assert minor_det==-1
    Ts=T0|{(0,3,1):1} # Add x1 y4 z2.
    assert all(Ts.get(w,0)==0 for w in WORDS if w.count(0)>=2)
    local,H=critical_hessian(Ts);assert len(H)==8
    hessian_det=det(H);assert hessian_det==1
    result={
      'status':'PASS','field_scope':'algebraically closed characteristic zero',
      'dimensions':DIMS,'fixed_support_one_based':SUPPORT_ONE,
      'allowed_support_zero_based':allowed,'linear_family_dimension':29,
      'universal_upper_bound':{
        'group_dimension':41,'quotient_dimension':len(outside),
        'identically_zero_action_columns':zero,
        'nonzero_symbolic_column_count':17,
        'proportional_columns':[
           {'label_zero_based':[1,2,3],'row_zero_based':[0,2,2],
            'coefficient_variable_zero_based':[0,3,2]},
           {'label_zero_based':[2,2,1],'row_zero_based':[0,2,2],
            'coefficient_variable_zero_based':[0,2,1]}],
        'projected_rank_at_most':16,'full_rank_at_most':45,
        'reason':'24 zero columns; two remaining columns lie in the same coordinate line for every tensor, so at most16 independent quotient columns.'},
      'lower_bound':{'jacobian_shape':[len(M),len(M[0])],
        'rank_over_Q':45,'minor_rows_zero_based':rr,
        'minor_columns_zero_based':cc,'minor_determinant':minor_det},
      'saturation_closure_dimension':45,
      'discriminant':{
        'critical_point_all_coordinates_e1':True,
        'tensor_support_one_based':SUPPORT_ONE+[(1,4,2)],
        'local_coordinate_labels_zero_based':local,
        'hessian':H,'hessian_determinant':hessian_det,
        'incidence_dimension':47,'image_dimension':47,
        'saturation_codimension_inside_discriminant':2},
      'scope':'Upper bound for this fixed-leading family only; no classification of all PBW families. Characteristic-zero generic differential rank identifies image dimension.'}
    target=data_path('pbw_geometry_certificate.json')
    target.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':'PASS','saturation_dimension':45,
        'minor_determinant':minor_det,'discriminant_dimension':47,
        'hessian_determinant':hessian_det,'certificate':str(target)},indent=2))

if __name__=='__main__':main()
