#!/usr/bin/env python3
"""Exact identities supporting the all-weight one-new-factor theorem.

The structural proof is in the one-factor section of the enlargement manuscript. This script
checks free-path adjugate identities, rational Sklyanin corner comparison,
off-corner presentation identities, and the full rational Hilbert matrix.
It does not replace the standard Sklyanin domain/Koszul theorem, and does
not claim exactness of two or more derived new factors or type447 regularity.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import argparse
import json

import sympy as S


def clean(p):
    return {w:a for w,a in p.items() if a}


def poly(*terms):
    p=defaultdict(int)
    for a,w in terms:p[tuple(w)]+=a
    return clean(p)


def substitute(p,maps):
    ans=defaultdict(int)
    for w,a in p.items():
        positions=[i for i,l in enumerate(w) if l in maps]
        assert len(positions)==1
        i=positions[0]
        for v,b in maps[w[i]].items():ans[w[:i]+v+w[i+1:]]+=a*b
    return clean(ans)


def adjugate():
    d={
      'rX':poly((1,('y','Z')),(1,('Y','z'))),
      'rY':poly((1,('z','X')),(1,('Z','x'))),
      'rZ':poly((1,('x','Y')),(1,('X','y')))}
    q={
      'X':poly((1,('x','y','rY')),(1,('rZ','z','x')),(-1,('x','rX','x'))),
      'Y':poly((1,('y','z','rZ')),(1,('rX','x','y')),(-1,('y','rY','y'))),
      'Z':poly((1,('z','x','rX')),(1,('rY','y','z')),(-1,('z','rZ','z')))}
    endpoints={'x':(0,1),'y':(1,2),'z':(2,0),'X':(0,1),'Y':(1,2),'Z':(2,0),
               'rX':(1,0),'rY':(2,1),'rZ':(0,2)}
    weights={g:(2 if g.startswith('r') else 1) for g in endpoints}
    for g,m in list(d.items())+list(q.items()):
        for w in m:
            assert endpoints[w[0]][0]==endpoints[g][0]
            assert endpoints[w[-1]][1]==endpoints[g][1]
            assert all(endpoints[a][1]==endpoints[b][0] for a,b in zip(w,w[1:]))
            assert sum(weights[a]for a in w)==weights[g]+(3 if g in q else 0)
    cycles=[('x','y','z'),('y','z','x'),('z','x','y')]
    records=[]
    for i,U in enumerate(('X','Y','Z')):
        r='r'+U
        qd=substitute(d[r],q)
        dq=substitute(q[U],d)
        assert qd==poly((1,cycles[(i+1)%3]+(r,)),(1,(r,)+cycles[i]))
        assert dq==poly((1,cycles[i]+(U,)),(1,(U,)+cycles[(i+1)%3]))
        records.append({'generator':U,'qd_terms':[{'coefficient':a,'word':list(w)}for w,a in qd.items()],
                        'dq_terms':[{'coefficient':a,'word':list(w)}for w,a in dq.items()]})
    return {'status':'PASS','free_path_identities':6,'q_internal_weight_shift':3,'identities':records}


def old_tensor():
    T={}; off=[(i,j)for i in range(3)for j in range(3)if i!=j]
    for k,(i,j) in enumerate(off):
        d=3-i-j; T[i,j,k]=5
        T[d,d,k]=-2 if(i,j)in[(1,2),(2,0),(0,1)]else-3
    return T,off


def corner():
    T,off=old_tensor()
    P=S.zeros(3,9)
    P[0,0]=5;P[0,5]=2;P[0,7]=3
    P[1,4]=5;P[1,6]=2;P[1,2]=3
    P[2,8]=5;P[2,1]=2;P[2,3]=3
    Rold=S.zeros(9,6)
    for(i,j,k),a in T.items():Rold[3*i+j,k]=a
    assert P*Rold==S.zeros(3,6)
    assert P.rank()==3 and Rold.rank()==6
    flatten_ranks=[]
    dims=(3,3,6)
    for axis in range(3):
        other=[a for a in range(3)if a!=axis]
        pairs=list(product(range(dims[other[0]]),range(dims[other[1]])))
        F=S.zeros(len(pairs),dims[axis])
        for row,pair in enumerate(pairs):
            for col in range(dims[axis]):
                ijk=[0,0,0];ijk[axis]=col
                ijk[other[0]]=pair[0];ijk[other[1]]=pair[1]
                F[row,col]=T.get(tuple(ijk),0)
        flatten_ranks.append(F.rank())
    assert flatten_ranks==[3,3,6]
    # S has the transposed old annihilator relations: parameters (3,2,5).
    R2=S.zeros(9,3)
    for k,i,j in product(range(3),repeat=3):R2[3*i+j,k]=P[k,3*j+i]
    F2=S.zeros(9,6)
    for k,(i,j)in enumerate(off):F2[3*j+i,k]=S.Rational(1,5)
    assert R2.rank()==3 and R2.row_join(F2).rank()==9
    cubic=[]
    for k,l in product(range(3),repeat=2):
        a=S.zeros(27,1);b=S.zeros(27,1)
        for i,j in product(range(3),repeat=2):
            a[9*i+3*j+l]=R2[3*i+j,k]
            b[9*l+3*i+j]=R2[3*i+j,k]
        cubic += [a,b]
    R3=S.Matrix.hstack(*cubic)
    assert R3.rank()==17
    DZ=[];ZD=[]
    for i,h in product(range(3),repeat=2):
        v=S.zeros(18,1)
        for j,k,l in product(range(3),range(6),range(3)):
            v[6*l+k]+=T.get((h,j,k),0)*P[l,3*i+j]
        DZ.append(v)
    for h,j in product(range(3),repeat=2):
        v=S.zeros(18,1)
        for i,k,l in product(range(3),range(6),range(3)):
            v[3*k+l]+=T.get((i,h,k),0)*P[l,3*i+j]
        ZD.append(v)
    DZ=S.Matrix.hstack(*DZ);ZD=S.Matrix.hstack(*ZD)
    FD=S.zeros(27,18);FZ=S.zeros(27,18)
    for l in range(3):
        for k,(i,j)in enumerate(off):
            FD[9*l+3*j+i,6*l+k]=S.Rational(1,5)
            FZ[9*j+3*i+l,3*k+l]=S.Rational(1,5)
    checks=[]
    for label,R,F in [('DZ',DZ,FD),('ZD',ZD,FZ)]:
        assert R.rank()==8
        assert R3.row_join(F*R).rank()==17
        assert R3.row_join(F).rank()==27
        checks.append({'space':label,'old_relation_rank':8,'S3_ideal_rank':17,
                       'image_of_relation_union_rank':17,'surjectivity_union_rank':27,
                       'multiplication_kernel_dimension':8})
    # The coefficient matrix in the three YZ relations is the outer product ss^T.
    for i,j in product(range(3),repeat=2):
        v=S.zeros(9,1)
        for k in range(6):v+=T.get((i,j,k),0)*F2[:,k]
        v[3*j+i]-=1
        assert R2.row_join(v).rank()==3
    # L_ij= sum_l P_l(i,j)s_l.  Both Ls and s^tL are the S quadratic relations.
    for i in range(3):
        a=S.zeros(9,1);b=S.zeros(9,1)
        for j,l in product(range(3),repeat=2):
            a[3*l+j]+=P[l,3*i+j]
            b[3*j+l]+=P[l,3*j+i]
        assert a==R2[:,i] and b==R2[:,i]
    x=S.Matrix([1,2,3]);y=S.Matrix([2,3,5]);z=S.Matrix([1,2,3,5,7,11])
    xy=P*S.Matrix(9,1,list(x*y.T))
    assert xy==S.Matrix([57,57,93])
    assert R2.row_join(F2*z).rank()==4
    control=S.Matrix([2,3,5])
    control_xy=P*S.Matrix(9,1,list(control*control.T))
    hesse=3*sum(a**3 for a in control)-16*control[0]*control[1]*control[2]
    assert hesse==0 and control_xy==S.Matrix([95,95,155])
    discriminant=(3**3+2**3+5**3)**3-27*3**3*2**3*5**3
    assert discriminant==3367000
    return {'status':'PASS','field':'Q','old_flattening_ranks':flatten_ranks,
            'Sklyanin_parameters':[3,2,5],'smooth_Hesse_discriminant':discriminant,
            'S2_dimension':6,'S3_dimension':10,'corner_checks':checks,
            'outer_product_identities':9,'left_and_right_Koszul_matrix_identities':6,
            'xy_coordinates':[int(v)for v in xy],'z_nonzero_in_S2':True,
            'negative_control':{'selector_x':[2,3,5],'selector_y':[2,3,5],
              'selector_z':[1,2,3,5,7,11],'Hesse_value_for_each_selector':int(hesse),
              'xy_coordinates':[int(v)for v in control_xy],
              'scope':'Checks the hypotheses of the explicit negative control: one-factor purity, but weight-five product obstruction implies enlarged nonregularity and hence square-zero non-Koszulity. No specific new-generator count beyond at least two is claimed.'},
            'scope':'Finite presentation identities used to identify the corner and off-corner modules in every degree; not a truncated Hilbert-series inference.'}


def hilbert():
    n,t=S.symbols('n t');u=t**3
    h=lambda d:S.expand((d+1)*(d+2)/2)
    assert S.expand(3*h(3*n)-h(3*n-1))==9*n*n+12*n+3
    assert S.expand(3*h(3*n+2)-h(3*n+1))==9*n*n+24*n+15
    assert S.expand(9*h(3*n-1)-6*h(3*n-2)+h(3*n-3))==18*n*n+18*n+1
    H=S.Matrix([[1+7*u+u*u,3*t*(1+5*u),3*t*t*(1+2*u)],
                [3*t*t*(5+u),1+34*u+u*u,3*t*(1+5*u)],
                [3*t*(2+u),3*t*t*(5+u),1+7*u+u*u]])/(1-u)**3
    M=S.Matrix([[0,3,0],[0,0,3],[6,0,0]])
    Q=S.eye(3)-M*t+M.T*t*t-S.eye(3)*t**3
    assert (H*Q-S.eye(3)).applyfunc(S.cancel)==S.zeros(3)
    assert (Q*H-S.eye(3)).applyfunc(S.cancel)==S.zeros(3)
    return {'status':'PASS','old_hilbert_matrix':[[str(S.factor(v))for v in row]for row in H.tolist()],
            'inverse_identity':'H(t) (I-Mt+M^Tt^2-It^3) = I = (I-Mt+M^Tt^2-It^3) H(t)',
            'off_corner_dimensions':['9n^2+12n+3','9n^2+24n+15'],
            'middle_corner_dimension':'18n^2+18n+1 (n>=1), with dimension1 at n=0',
            'scope':'Full rational identity; the proof of the actual Hilbert series uses the module presentations and the exact Sklyanin Koszul complexes.'}


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    out={'status':'PASS','formal_adjugate':adjugate(),'Sklyanin_corner':corner(),'old_Hilbert_identity':hilbert(),
         'theorem_scope':'All internal weights in the one-new-factor cobar summand for the explicit selector triple; no claim for two or more factors and no type447 regularity claim.',
         'external_input':'The nondegenerate ordinary Sklyanin algebra S(3,2,5) is a domain and has its exact degree-three Koszul resolution.'}
    text=json.dumps(out,ensure_ascii=False,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    else:print(text)


if __name__=='__main__':main()
