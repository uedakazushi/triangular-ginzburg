#!/usr/bin/env python3
"""(G) と (S) を同時に満たす非正則な 344/444 の証明書。
exact_linear_algebra.py, hilbert_exact.py, weighted_ginzburg.py と同じ場所で実行。
依存: Python 3, python-flint。全称的な (G) の証明は TeX 本文にある。
"""
import json
from pathlib import Path
from certificate_io import data_path
from exact_linear_algebra import flattening, endomorphism_matrix, raw_quotient
from hilbert_exact import hilbert, forced
from weighted_ginzburg import WeightedGinzburg, modular_rank

PRIME = 65521
TERMS344 = [(1,1,1),(1,2,2),(1,3,3),(1,4,4),
            (2,1,1),(2,1,2),(2,3,4),(3,2,1),(3,4,3),(3,1,4)]
TERMS444 = [(1,1,1),(1,3,3),(2,1,1),(2,1,2),(2,3,4),
            (3,2,1),(3,4,3),(3,1,4),(4,2,2),(4,4,4)]

def tensor(terms):
    return {tuple(i-1 for i in w): 1 for w in terms}

def lowweight(ds, T, bound):
    dg = WeightedGinzburg(ds,T)
    out = []
    for wt in range(2,bound+1):
        for start in range(3):
            bases, columns, minq = dg.finite_complex(start,wt)
            # finite_complex checks every entry of d^2=0 over the integers.
            ranks = {q: modular_rank(len(bases[q+1]),columns[q],PRIME)
                     for q in range(minq,0)}
            hs = {q:len(bases[q])-ranks.get(q,0)-ranks.get(q-1,0)
                  for q in range(minq,1)}
            out.append({"weight":wt,"start":start,
                        "term_dimensions":{q:len(bases[q]) for q in bases},
                        "modular_differential_ranks":ranks,"modular_cohomology":hs})
    return out

def direct_cycle_444(T):
    dg = WeightedGinzburg((4,4,4),T)
    def parse(s):
        result=[]
        for label in s.split():
            axis="xyz".index(label[0])
            index=int(label[1:].rstrip("*"))-1
            g=dg.groups[axis][index]
            if label.endswith("*"):g+=dg.m
            result.append(g)
        return tuple(result)
    theta={parse(s):c for s,c in [
        ("y1 y2* y2",1),("y3 z3 z1*",1),("y3 z3 z2*",-1),
        ("y3 z4 z2*",1),("y3 y3* y1",-1),("x1* x3 y2",-1),
        ("x1* x4 y2",1),("x2* x4 y2",-1)]}
    functional={parse("y1 z3 z3*"):1,parse("y1 y2* y2"):1}
    dtheta={}
    for word,c in theta.items():
        for out,v in dg.differential(word).items():
            dtheta[out]=dtheta.get(out,0)+c*v
            if not dtheta[out]:del dtheta[out]
    assert not dtheta
    evaluate=lambda v:sum(c*v.get(w,0) for w,c in functional.items())
    assert evaluate(theta)==1
    boundary_words=[w for w,q in dg.paths(1,4) if q==-2]
    for w in boundary_words:assert evaluate(dg.differential(w))==0
    return {"cycle":"PASS","nonboundary":"PASS",
            "boundary_basis_size":len(boundary_words),"pairing":1}

def main():
    results={"field":"Q","modular_prime":PRIME,
             "modular_scope":"Exactness modulo the prime plus integer d^2=0 implies rational exactness. Rational H^0 is computed separately.",
             "G_scope":"All nonzero contractions are proved to have rank at least two by elementary minor arguments in the Japanese TeX proof.",
             "cases":[]}
    for name,ds,terms,bound in [
            ("T344",(3,4,4),TERMS344,6),("T444",(4,4,4),TERMS444,4)]:
        T=tensor(terms)
        flats=[flattening(ds,T,a) for a in range(3)]
        ends=[endomorphism_matrix(ds,T,a) for a in range(3)]
        assert flats==list(ds)
        assert [x["endomorphism_dimension"] for x in ends]==[1,1,1]
        hs=hilbert(ds,T,bound,None)
        required=forced(ds,bound)
        weighted=lowweight(ds,T,bound)
        case={"name":name,"dimensions":ds,"terms_one_based":terms,
              "flattening_ranks":flats,"endomorphism_matrices":ends,
              "rational_Hilbert_dimensions":hs,
              "regularity_required_dimensions":required,
              "weighted_complexes":weighted}
        if name=="T344":
            assert hs[:6]==required[:6]
            assert hs[6]==[231,231,165] and required[6]==[231,231,161]
            for r in weighted:
                if r["weight"]<=5:
                    assert all(v==0 for q,v in r["modular_cohomology"].items() if q<0)
                else:
                    assert all(v==0 for q,v in r["modular_cohomology"].items() if q<-1)
            assert [r["modular_cohomology"][-1] for r in weighted if r["weight"]==6]==[0,0,4]
            case["rational_conclusion"]={"negative_cohomology_vanishes_through_weight":5,
                                         "H_minus_1_weight_6_22":4,
                                         "uniform_finite_weight_bound_if_any_at_least":6}
        else:
            assert hs[4]==[88,89,88] and required[4]==[88,88,88]
            case["raw_degree4_matrices"]=[raw_quotient(ds,T,4,i) for i in range(3)]
            case["explicit_nonboundary_cycle"]=direct_cycle_444(T)
            case["rational_conclusion"]={"H_minus_1_weight_4_12":1}
        results["cases"].append(case)
    results["status"]="PASS"
    output=data_path('verification_results.json')
    output.write_text(json.dumps(results,ensure_ascii=False,indent=2))
    print(json.dumps({"status":"PASS","results":str(output),
                      "T344_first_obstruction_weight":6,
                      "T344_H_minus_1_6_22":4,
                      "T444_H_minus_1_4_12":1},indent=2))

if __name__=="__main__":
    main()

