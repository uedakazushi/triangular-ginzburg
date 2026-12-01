"""Finite weight pieces of the Ginzburg differential.

Paths are written in travel order. The construction checks d squared over Z.
Finite-field ranks certify bounded vanishing over Q, never all-weight vanishing.
"""
from collections import defaultdict
from functools import lru_cache
from flint import nmod_mat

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

