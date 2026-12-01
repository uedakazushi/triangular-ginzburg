#!/usr/bin/env python3
"""Exact checks for the relation-space incidence obstruction.

The general theorem is proved in the accompanying text. This script checks
its free-path polynomial identity with an indeterminate alpha, then rebuilds
an actual (4,4,7) potential from a regular symmetric (3,3,6) base, with a
non-coordinate decomposable relation and alpha=8. The differential is computed
from cyclic derivatives. It also enumerates every degree -2 weight-four path
at the relevant endpoints and checks the non-boundary coefficient. There is
no inference of all-degree regularity from finite Hilbert data.
"""
from collections import defaultdict
from itertools import product
import json
import sympy as sp


def add_into(out, word, coefficient):
    out[word] = sp.expand(out.get(word, 0) + coefficient)
    if out[word] == 0:
        del out[word]


def linear_combination(terms):
    result = {}
    for coefficient, word in terms:
        add_into(result, tuple(word), coefficient)
    return result


def multiply(*expressions):
    result = {(): sp.Integer(1)}
    for expr in expressions:
        nxt = {}
        for w, c in result.items():
            for v, d in expr.items():
                add_into(nxt, w + v, c * d)
        result = nxt
    return result


def scaled(expr, scalar):
    return {w: sp.expand(scalar * c) for w, c in expr.items() if scalar*c != 0}


def total(*expressions):
    out = {}
    for expr in expressions:
        for w,c in expr.items():
            add_into(out,w,c)
    return out


def differential(expr, generator_d, degrees):
    out={}
    for w,c in expr.items():
        preceding_degree=0
        for i,g in enumerate(w):
            sign=(-1)**(preceding_degree % 2)
            for v,d in generator_d.get(g,{}).items():
                add_into(out,w[:i]+v+w[i+1:],sign*c*d)
            preceding_degree += degrees[g]
    return out


def monomial(g):
    return {(g,):sp.Integer(1)}


def cycle(x,y,z,rstar,X,Y,Z,Xstar,Ystar,Zstar,alpha):
    return total(
        multiply(z,Zstar,z),multiply(Z,rstar,z),multiply(z,rstar,Z),
        scaled(multiply(Z,Zstar,Z),alpha),
        scaled(multiply(Ystar,y,z),-1),
        scaled(multiply(Ystar,Y,Z),-alpha),
        scaled(multiply(z,x,Xstar),-1),
        scaled(multiply(Z,X,Xstar),-alpha))


def formal_check():
    alpha=sp.symbols('alpha')
    original=['x','y','z','X','Y','Z']
    reverse=['r*','X*','Y*','Z*']
    degrees={g:0 for g in original}|{g:-1 for g in reverse}
    d={
        'r*':linear_combination([(1,('x','y')),(alpha,('X','Y'))]),
        'Z*':linear_combination([(1,('x','Y')),(1,('X','y'))]),
        'X*':linear_combination([(1,('y','Z')),(1,('Y','z'))]),
        'Y*':linear_combination([(1,('z','X')),(1,('Z','x'))]),
    }
    theta=cycle(*[monomial(g) for g in ['x','y','z','r*','X','Y','Z','X*','Y*','Z*']],alpha)
    assert differential(theta,d,degrees)=={}
    assert theta[('z','Z*','z')]==1
    return {'coefficient_ring':'Z[alpha]','cycle_terms':len(theta),
            'differential_is_zero':True,'distinguished_coefficient':1}


def actual_tensor_check():
    dims=(4,4,7); groups=[[f'{p}{i}' for i in range(n)] for p,n in zip('xyz',dims)]
    pairs=[(i,j) for i in range(3) for j in range(i,3)]
    tensor={}
    for k,(i,j) in enumerate(pairs):
        tensor[i,j,k]=1
        tensor[j,i,k]=1
    xv=(1,1,0); yv=(1,1,0); zv=(1,2,3,5,7,11)
    lv=(1,1,0,1,0,0)
    for i,c in enumerate(xv):
        if c:tensor[i,3,6]=c
    for j,c in enumerate(yv):
        if c:tensor[3,j,6]=c
    for k,c in enumerate(zv):
        if c:tensor[3,3,k]=c
    alpha=sum(a*b for a,b in zip(lv,zv));assert alpha==8
    metadata={}; d={}
    for typ,group in enumerate(groups):
        for g in group:
            metadata[g]=(typ,(typ+1)%3,0,1)
            metadata[g+'*']=((typ+1)%3,typ,-1,2)
            d[g+'*']={}
    for indices,coefficient in tensor.items():
        word=tuple(groups[t][indices[t]] for t in range(3))
        for t in range(3):
            add_into(d[word[t]+'*'],(word[(t+1)%3],word[(t+2)%3]),coefficient)
    for i in range(3):
        g='t'+str(i);metadata[g]=(i,i,-2,3);d[g]={}
        for group in groups:
            for a in group:
                src,dst,_,_=metadata[a]
                if src==i:add_into(d[g],(a,a+'*'),1)
                if dst==i:add_into(d[g],(a+'*',a),-1)
    degrees={g:m[2] for g,m in metadata.items()}
    vec=lambda gs,coeff:linear_combination([(c,(g,)) for g,c in zip(gs,coeff) if c])
    x=vec(groups[0][:3],xv); y=vec(groups[1][:3],yv); z=vec(groups[2][:6],zv)
    rs=vec([g+'*' for g in groups[2][:6]],lv)
    X,Y,Z=map(monomial,[groups[0][3],groups[1][3],groups[2][6]])
    Xs,Ys,Zs=map(monomial,[groups[0][3]+'*',groups[1][3]+'*',groups[2][6]+'*'])
    assert differential(rs,d,degrees)==total(multiply(x,y),scaled(multiply(X,Y),alpha))
    theta=cycle(x,y,z,rs,X,Y,Z,Xs,Ys,Zs,alpha)
    assert differential(theta,d,degrees)=={}
    distinguished=('z0','z6*','z0')
    assert theta[distinguished]==1
    # Weight four and degree -2 permit exactly two reverse arrows, or one
    # loop and one ordinary arrow. Enumerate all pairs, including endpoints.
    basis=[]
    for g,h in product(metadata,repeat=2):
        mg,mh=metadata[g],metadata[h]
        if mg[0]==2 and mg[1]==mh[0] and mh[1]==0 and mg[2]+mh[2]==-2 and mg[3]+mh[3]==4:
            basis.append((g,h))
    assert len(basis)==30
    assert all(differential({w:1},d,degrees).get(distinguished,0)==0 for w in basis)
    return {'dimensions':dims,'lambda':lv,'chosen_x':xv,'chosen_y':yv,'chosen_z':zv,
            'alpha':alpha,'expanded_cycle_terms':len(theta),
            'differential_is_zero':True,'all_boundary_candidates':len(basis),
            'distinguished_word':distinguished,'cycle_coefficient':1,
            'all_boundary_coefficients':0}


def quantum_geometry_check():
    x1,x2,y1,y2,s,t=sp.symbols('x1 x2 y1 y2 s t')
    equations=[y1+x1,y2+x2,x1*y2+x2*y1]
    gb=sp.groebner(equations,y1,y2,x1,x2)
    assert list(gb)==[x1+y1,x2+y2,x1*x2]
    for i,j in [(0,1),(0,2),(1,2)]:
        x=[0,0,0];y=[0,0,0];x[i]=y[i]=s;x[j]=t;y[j]=-t
        assert all(sp.expand(x[a]*y[b]+x[b]*y[a])==0 for a,b in [(0,1),(0,2),(1,2)])
    return {'chart_groebner_basis':[str(g) for g in gb],
            'parametrized_components':3,'all_component_equations_vanish':True}


def main():
    print(json.dumps({'status':'PASS','formal_cycle':formal_check(),
                      'actual_tensor':actual_tensor_check(),
                      'quantum_incidence':quantum_geometry_check(),
                      'scope':'Exact free-path identity and non-boundary coefficient; no all-degree existence inference.'},indent=2))

if __name__=='__main__':main()
