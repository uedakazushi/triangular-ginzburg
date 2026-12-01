#!/usr/bin/env python3
"""Exact symbolic check of the cited paper's cyclic normalization and determinants."""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from certificate_io import data_path
import itertools
import json
import sympy as s

def cyclic(word):
    return min(word[i:] + word[:i] for i in range(len(word)))

def quotient(poly):
    out = defaultdict(Fraction)
    for word, coefficient in poly:
        out[cyclic(tuple(word))] += coefficient
    return {word: coefficient for word, coefficient in out.items() if coefficient}

def w_ijk(i,j,k):
    return quotient([(w,Fraction(sign,3)) for sign,w in
        [(1,(i,j,k)),(1,(k,i,j)),(1,(j,k,i)),
         (-1,(k,j,i)),(-1,(i,k,j)),(-1,(j,i,k))]])

def symmetrization(word):
    return quotient([(w,Fraction(1,6)) for w in itertools.permutations(word)])

normalization = {}
for i,j in [(0,1),(0,2),(1,2)]:
    normalization[f'w{i}{j}3'] = w_ijk(i,j,3) == quotient(
        [((3,i,j),Fraction(1)),((3,j,i),Fraction(-1))])
    normalization[f'sym_z_x{i}_x{j}'] = symmetrization((3,i,j)) == quotient(
        [((3,i,j),Fraction(1,2)),((3,j,i),Fraction(1,2))])
for i in range(3):
    normalization[f'sym_z_x{i}_square'] = symmetrization((3,i,i)) == quotient(
        [((3,i,i),Fraction(1))])

a0,a1,a2,a3,lam=s.symbols('a0 a1 a2 a3 lambda')
v=s.Matrix([-a3,a1,-a2])
K=s.Matrix([[0,a2,a1],[-a2,0,a3],[-a1,-a3,0]])
ss=s.symbols('s00 s01 s02 s11 s12 s22')
S=s.Matrix([[ss[0],ss[1],ss[2]],[ss[1],ss[3],ss[4]],[ss[2],ss[4],ss[5]]])
identity=s.expand((lam*S+K).det()-lam**3*S.det()-lam*(v.T*S*v)[0])
assert identity==0
forms=[
 ('x0x2-x1^2',s.Matrix([[0,0,s.Rational(1,2)],[0,-1,0],[s.Rational(1,2),0,0]]),
  lam*(lam**2/s.Integer(4)+a2*a3-a1**2)),
 ('x0x1',s.Matrix([[0,s.Rational(1,2),0],[s.Rational(1,2),0,0],[0,0,0]]),-lam*a1*a3),
 ('x0^2',s.diag(1,0,0),lam*a3**2),
 ('zero',s.zeros(3),s.Integer(0)),
]
determinants={}
for name,mat,want in forms:
    got=s.factor((lam*mat+K).det())
    assert s.expand(got-want)==0
    determinants[name]=str(got)
assert all(normalization.values())
result={'status':'PASS','arithmetic':'exact rational symbolic arithmetic',
        'normalization':normalization,'general_determinant_identity':str(identity),
        'determinants':determinants,
        'scope':'Sufficient conditions only; does not settle detQ=0 or cone case.'}
out=data_path('determinant_certificate.json')
out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,ensure_ascii=False,indent=2))
