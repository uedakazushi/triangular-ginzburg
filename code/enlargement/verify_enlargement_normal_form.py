#!/usr/bin/env python3
"""Exact small normal-form and parity-degeneration certificates.

All matrix identities and the old cubic annihilator calculation are over Q.
Quadraticity of the 36-dimensional square-zero degeneration is certified by
maximal ranks modulo 1000003, which lift to Q.  No all-degree Koszulity or
regularity conclusion is claimed for this degeneration or for type447.
"""
from itertools import product
from pathlib import Path
import argparse
import json
import math

import sympy as S
from flint import nmod_mat


def serial(M):
    return [[str(M[i,j]) for j in range(M.cols)] for i in range(M.rows)]


def tensor():
    T={}
    off=[(i,j) for i in range(3) for j in range(3) if i!=j]
    for k,(i,j) in enumerate(off):
        d=3-i-j
        T[i,j,k]=5
        T[d,d,k]=-2 if (i,j) in [(1,2),(2,0),(0,1)] else -3
    return T


def normal_form(T):
    x=S.Matrix([1,2,3]); e1=S.Matrix([1,0,0]); e2=S.Matrix([0,1,0])
    y=S.Matrix([2,3,5]); z=S.Matrix([1,2,3,5,7,11])
    def N(v):
        a,b,c=v
        return S.Matrix([[5*a,3*c,2*b],[2*c,5*b,3*a],[3*b,2*a,5*c]])
    R=S.zeros(9,6)
    for (i,j,k),a in T.items(): R[3*i+j,k]=a
    assert R.rank()==6
    P=S.Matrix.hstack(N(S.eye(3)[:,0]),N(S.eye(3)[:,1]),N(S.eye(3)[:,2]))
    # P columns are ordered (X coordinate first, Y coordinate second).
    assert P*R==S.zeros(3,6) and P.rank()==3
    assert N(x).det()==-120
    L=[N(x).inv()*N(e) for e in (e1,e2)]
    RN=[]
    for e,Li in zip((e1,e2),L):
        for j in range(3):
            v=S.eye(3)[:,j]
            RN.append(S.Matrix(9,1,list(e*v.T-x*(Li*v).T)))
    RN=S.Matrix.hstack(*RN)
    A=R.gauss_jordan_solve(RN)[0]
    assert A.det()!=0 and R*A==RN
    assert L[0]*y==L[1]*y==S.Matrix([S.Rational(181,40),-S.Rational(33,40),-S.Rational(13,10)])
    assert S.Matrix.hstack(y,L[0]*y,L[1]*y).rank()==2
    assert P*S.Matrix(9,1,list((e1-e2)*y.T))==S.zeros(3,1)
    cn=A.T*z
    assert cn==S.Matrix([S.Rational(36,5),-S.Rational(11,100),-S.Rational(1087,200),S.Rational(27,200),-S.Rational(389,40),S.Rational(97,25)])
    return {'selector_x':list(x),'selector_y':list(y),
            'complement_e1':list(e1),'complement_e2':list(e2),
            'det_m_x':-120,'L1':serial(L[0]),'L2':serial(L[1]),
            'old_to_normal_relation_basis':serial(A),
            'normal_z_coefficients':[str(a) for a in cn],
            'rank_y_L1y_L2y':2,'point_incidence_vector':[1,-1,0],
            'scope':'Exact normal form and point-incidence identification only.'}


def old_annihilator(T):
    x=[1,2,3]
    # XY relations are the six Z derivatives; YZ relations the three X derivatives.
    Rxy=S.zeros(9,6); Ryz=S.zeros(18,3)
    for (i,j,k),a in T.items():
        Rxy[3*i+j,k]=a; Ryz[6*j+k,i]=a
    columns=[]
    for k in range(6):
        for l in range(6):
            v=S.zeros(54,1)
            for i,j in product(range(3),repeat=2):v[(3*i+j)*6+l]=Rxy[3*i+j,k]
            columns.append(v)
    for i in range(3):
        for h in range(3):
            v=S.zeros(54,1)
            for j,k in product(range(3),range(6)):v[(3*i+j)*6+k]=Ryz[6*j+k,h]
            columns.append(v)
    Rel=S.Matrix.hstack(*columns)
    X=S.zeros(54,18)
    for i,j,k in product(range(3),range(3),range(6)):X[(3*i+j)*6+k,6*j+k]=x[i]
    rrel=Rel.rank()
    image_rank=S.Matrix.hstack(Rel,X).rank()-rrel
    assert Ryz.rank()==3 and rrel==44 and image_rank==10
    assert Rel.row_join(X*Ryz).rank()==rrel
    return {'domain_dimension':18-Ryz.rank(),'target_dimension':54-rrel,
            'selector_multiplication_rank':image_rank,
            'kernel_dimension':18-Ryz.rank()-image_rank,
            'field':'Q','degree':'x:A_(2,1-to-0) -> A_(3,0-to-0)',
            'scope':'Exact 5-dimensional right annihilator of x; excludes left C-flatness.'}


def right_module_relation_rank(T,y):
    Y=S.Matrix([y]); H=S.Matrix.hstack(*Y.nullspace())
    M=S.zeros(6,6)
    for a in range(2):
        for i in range(3):
            for j in range(3):
                for k in range(6):M[k,3*a+i]+=H[j,a]*T.get((i,j,k),0)
    rank=M.rank()
    return {'y':y,'dim_y_perp':2,'relation_map_shape':[6,6],
            'relation_map_rank':rank,'quadratic_first_syzygy_generators':6-rank,
            'cubic_second_syzygy_generators_if_rank_6':5 if rank==6 else None}


def left_module_relation_rank(T,x):
    H=S.Matrix.hstack(*S.Matrix([x]).nullspace())
    M=S.zeros(6,6)
    for a in range(2):
        for j in range(3):
            for i in range(3):
                for k in range(6):M[k,3*a+j]+=H[i,a]*T.get((i,j,k),0)
    rank=M.rank()
    assert rank==6
    return {'x':x,'dim_x_perp':2,'relation_map_shape':[6,6],
            'relation_map_rank':rank,'quadratic_first_syzygy_generators':0,
            'cubic_second_syzygy_generators':5}


def impossible_linear_betti():
    # If M_y were linear, beta(t)=H_M(-t) H_E(-t)^(-1).
    M=S.Matrix([[0,3,0],[0,0,3],[6,0,0]])
    Q=[S.eye(3)]
    for n in range(1,4):
        q=M.T*Q[n-1]
        if n>=2:q-=M*Q[n-2]
        if n>=3:q+=Q[n-3]
        Q.append(q)
    rows=[]
    for n in range(4):
        b=Q[n][2,:]
        if n:b-=Q[n-1][1,:]
        rows.append([int(a) for a in b])
    assert rows==[[0,0,1],[0,2,0],[0,0,0],[0,0,-5]]
    return {'hypothetical_linear_betti_rows':rows,
            'scope':'Negative degree3 coefficient independently excludes a linear right E-resolution of M_y. It does not exclude Koszulity of E⋉F.'}


def integer_kernel(M):
    ans=[]
    for v in M.nullspace():
        den=S.ilcm(*[a.q for a in v]); iv=[int(den*a) for a in v]
        gcd=math.gcd(*iv)
        ans.append([a//gcd for a in iv])
    return ans


def squarezero_quadraticity(T,prime):
    dims=(4,4,7); ext=dict(T)
    for i,a in enumerate((1,2,3)):ext[i,3,6]=a
    for j,a in enumerate((2,3,5)):ext[3,j,6]=a
    for k,a in enumerate((1,2,3,5,7,11)):ext[3,3,k]=a
    kernels={}
    for start in range(3):
        g=(start-1)%3; h=(start-2)%3; k=start
        M=S.zeros(dims[k],dims[g]*dims[h])
        for i,j in product(range(dims[g]),range(dims[h])):
            if i==dims[g]-1 and j==dims[h]-1:continue
            for l in range(dims[k]):
                ijk=[0,0,0];ijk[g]=i;ijk[h]=j;ijk[k]=l
                M[l,dims[h]*i+j]=ext.get(tuple(ijk),0)
        assert M.rank()==dims[k]
        kernels[start]=integer_kernel(M)
    records=[]
    for n in (3,4):
        for start in range(3):
            sizes=[dims[(start-j-1)%3] for j in range(n)]
            words=list(product(*[range(d) for d in sizes]))
            index={w:i for i,w in enumerate(words)}
            rows=[]
            for pos in range(n-1):
                local_start=(start-pos)%3
                for pre in product(*[range(d) for d in sizes[:pos]]):
                    for post in product(*[range(d) for d in sizes[pos+2:]]):
                        for relation in kernels[local_start]:
                            row=[0]*len(words)
                            for i,j in product(range(sizes[pos]),range(sizes[pos+1])):
                                a=relation[i*sizes[pos+1]+j]
                                if a:row[index[pre+(i,j)+post]]=a%prime
                            rows.append(row)
            M=nmod_mat(rows,prime)
            rank=M.rank(); quotient=len(words)-rank
            assert quotient==(1 if n==3 else 0),(start,n,quotient)
            records.append({'degree':n,'start':start,'word_count':len(words),
                            'relation_rows':len(rows),'rank_mod_prime':rank,
                            'quotient_dimension':quotient})
    return {'status':'QUADRATIC_OVER_Q','prime':prime,'records':records,
            'lifting':'Degree 3 maps onto the known 1-dimensional B_3; the modular rank reaches its upper bound. Degree 4 has full relation rank. Both ranks therefore hold over Q, proving quadraticity in every degree.',
            'scope':'Quadraticity only. This is not a Koszulity or regularity certificate.'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    T=tensor()
    normal=normal_form(T)
    # Convert SymPy integers in selector lists before serializing.
    for name in ('selector_x','selector_y','complement_e1','complement_e2'):
        normal[name]=list(map(int,normal[name]))
    out={'status':'PASS','base':'Sklyanin (p,q,r)=(2,3,5)',
         'normal_form':normal,'old_selector_annihilator':old_annihilator(T),
         'right_module_tests':[right_module_relation_rank(T,[2,3,5]),right_module_relation_rank(T,[1,1,1])],
         'left_module_test':left_module_relation_rank(T,[1,2,3]),
         'module_hilbert_obstruction':impossible_linear_betti(),
         'squarezero_quadraticity':squarezero_quadraticity(T,1000003),
         'global_scope':'No all-degree type447 regularity or nonregularity claim.'}
    text=json.dumps(out,ensure_ascii=False,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    else:print(text)


if __name__=='__main__':main()
