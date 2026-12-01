#!/usr/bin/env python3
"""Exact bounded-weight witnesses for the remaining triangular-quiver types.

Explicit integer potentials are read from integer_tensors.json. All
negative-degree Ginzburg cohomology through weight 5 is checked over F_p.
The differential squares to zero over Z, checked directly. Modular ranks are
lower bounds on rational ranks; exactness over F_p therefore implies exactness
over Q in these finite complexes. This proves no assertion in higher weights
and is NOT a test for all-degree Ginzburg regularity.

Requires python-flint and SymPy (only primality testing uses SymPy).
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import gc
from pathlib import Path
from itertools import product
import json
import sys
import time
from flint import nmod_mat
from sympy import isprime


def integer_potential(dims):
    data = json.loads(Path(__file__).with_name('integer_tensors.json').read_text())
    key = ','.join(map(str, dims))
    if key not in data:
        raise ValueError('No explicit tensor is supplied for type ' + key)
    return {tuple(row['indices']): row['coefficient'] for row in data[key]}


def add(out,key,value):
    out[key]=out.get(key,0)+value
    if out[key]==0:del out[key]


class WeightedGinzburg:
    def __init__(self,dims,tensor):
        self.dims=dims
        self.metadata=[]
        self.labels=[]
        self.groups=[]
        for typ,n in enumerate(dims):
            group=[]
            for j in range(n):
                group.append(len(self.metadata))
                self.metadata.append((typ,(typ+1)%3,0,1))
                self.labels.append(f'{"xyz"[typ]}{j}')
            self.groups.append(group)
        self.m=len(self.metadata)
        for i in range(self.m):
            src,dst,_,_=self.metadata[i]
            self.metadata.append((dst,src,-1,2))
            self.labels.append(self.labels[i]+'*')
        for i in range(3):
            self.metadata.append((i,i,-2,3));self.labels.append('t'+str(i))
        self.diff=[{} for _ in self.metadata]
        for idx,coefficient in tensor.items():
            word=tuple(self.groups[t][idx[t]] for t in range(3))
            for t in range(3):
                add(self.diff[word[t]+self.m],(word[(t+1)%3],word[(t+2)%3]),coefficient)
        for i in range(3):
            dg=self.diff[2*self.m+i]
            for a in range(self.m):
                src,dst,_,_=self.metadata[a]
                if src==i:add(dg,(a,a+self.m),1)
                if dst==i:add(dg,(a+self.m,a),-1)
        self.outgoing=[[i for i,m in enumerate(self.metadata) if m[0]==v] for v in range(3)]

    @lru_cache(maxsize=None)
    def paths(self,start,weight):
        if weight==0:return (((),0),)
        result=[]
        for g in self.outgoing[start]:
            src,dst,degree,w=self.metadata[g]
            if w<=weight:
                for tail,q in self.paths(dst,weight-w):
                    result.append(((g,)+tail,degree+q))
        return tuple(result)

    def differential(self,word):
        result={};degree=0
        for j,g in enumerate(word):
            sign=1 if degree%2==0 else -1
            for v,c in self.diff[g].items():
                add(result,word[:j]+v+word[j+1:],sign*c)
            degree+=self.metadata[g][2]
        return result

    def finite_complex(self,start,weight):
        bases=defaultdict(list)
        for w,q in self.paths(start,weight):bases[q].append(w)
        minq=min(bases)
        index={q:{w:j for j,w in enumerate(bases[q])} for q in range(minq,1)}
        columns={}
        for q in range(minq,0):
            columns[q]=[]
            for w in bases[q]:
                columns[q].append({index[q+1][v]:c for v,c in self.differential(w).items()})
        # Exact Z check; not merely modulo the chosen prime.
        for q in range(minq,-1):
            for col in columns[q]:
                comp={}
                for j,c in col.items():
                    for row,d in columns[q+1][j].items():add(comp,row,c*d)
                assert not comp,('d^2',start,weight,q)
        return bases,columns,minq


def modular_rank(rows,columns,prime):
    m=nmod_mat(rows,len(columns),prime)
    for j,col in enumerate(columns):
        for i,value in col.items():m[i,j]=value%prime
    rank=m.rank()
    del m
    return rank


def expected_coefficients(dims,n):
    a,b,c=dims;M=[[0,a,0],[0,0,b],[c,0,0]]
    MT=[list(row) for row in zip(*M)]
    H=[[[int(i==j) for j in range(3)] for i in range(3)]]
    for k in range(1,n+1):
        nxt=[[sum(M[i][l]*H[k-1][l][j] for l in range(3)) for j in range(3)] for i in range(3)]
        if k>=2:
            for i,j in product(range(3),repeat=2):nxt[i][j]-=sum(MT[i][l]*H[k-2][l][j] for l in range(3))
        if k>=3:
            for i,j in product(range(3),repeat=2):nxt[i][j]+=H[k-3][i][j]
        H.append(nxt)
    return [[H[k][i][(i+k)%3] for i in range(3)] for k in range(n+1)]


def check(dims,max_weight,prime):
    tensor=integer_potential(dims);dg=WeightedGinzburg(dims,tensor)
    expected=expected_coefficients(dims,max_weight);results=[]
    for weight in range(2,max_weight+1):
        for start in range(3):
            tick=time.monotonic();bases,cols,minq=dg.finite_complex(start,weight)
            ranks={q:modular_rank(len(bases[q+1]),cols[q],prime) for q in range(minq,0)}
            cohom={q:len(bases[q])-ranks.get(q,0)-ranks.get(q-1,0) for q in range(minq,1)}
            ok=all(cohom[q]==0 for q in range(minq,0))
            assert ok,(dims,weight,start,cohom)
            assert cohom[0]==expected[weight][start]
            result={'weight':weight,'start':start,'end':(start+weight)%3,
                    'degrees':list(range(minq,1)),
                    'dimensions':[len(bases[q]) for q in range(minq,1)],
                    'differential_ranks_mod_p':[ranks[q] for q in range(minq,0)],
                    'cohomology_dimensions_over_Q':[cohom[q] for q in range(minq,1)],
                    'differential_squares_to_zero_over_Z':True}
            results.append(result)
            print(f'PASS {dims} weight {weight}, start {start} ({time.monotonic()-tick:.2f}s)',file=sys.stderr,flush=True)
            del bases,cols;gc.collect()
    return {'type':dims,'potential_coefficients':[{'indices':k,'coefficient':v} for k,v in tensor.items()],
            'complexes':results,'negative_cohomology_vanishes_through_weight':max_weight}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-weight',type=int,default=5)
    parser.add_argument('--prime',type=int,default=1000003)
    parser.add_argument('--types',nargs='*',default=['3,4,6','4,4,7'])
    args=parser.parse_args()
    assert 2<=args.max_weight<=5,'This bounded certificate is designed for weights 2 through 5.'
    assert isprime(args.prime)
    types=[tuple(map(int,t.split(','))) for t in args.types]
    assert all(len(t)==3 and min(t)>0 for t in types)
    cases=[check(dims,args.max_weight,args.prime) for dims in types]
    print(json.dumps({'status':'PASS','prime':args.prime,'cases':cases,
                      'lifting_argument':'All matrices have integer entries and d^2=0 over Z. Their ranks over Q are at least their ranks over F_p. Exactness over F_p saturates each rank-sum bound in negative degrees, hence the same complexes are exact there over Q.',
                      'scope':'Only the displayed finite weights. No claim of all-degree Ginzburg regularity or existence classification.'},indent=2))

if __name__=='__main__':main()
