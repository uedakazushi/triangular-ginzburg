#!/usr/bin/env python3
"""Exact certificates for generic quadratic Frobenius models.

This does NOT assert Koszulity or Ginzburg regularity of the 346/447 examples.
The general generic-quadraticity theorem is proved by incidence dimensions,
not by these finite examples. Requires SymPy; --sl2 additionally uses the
accompanying path_quotients.py for two exact nonregular special tensors.
"""
import argparse
import itertools
import json
import random
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def rank(rows):
    return DomainMatrix.from_Matrix(sp.Matrix(rows)).convert_to(sp.QQ).rank()


def check_bar_conventions(dims, tensor):
    """Dualize the explicit E products, reverse endpoints/order, and desuspend.

    Cobar symbols dual to E_2 map to minus the Ginzburg reverse arrows.
    The comparison checks the ordinary-arrow order and both loop signs.
    """
    products = {}
    for (i,j,k), value in tensor.items():
        if not value:
            continue
        for left, right, out in [((1,1,j),(1,0,i),(2,2,k)),
                                 ((1,2,k),(1,1,j),(2,0,i)),
                                 ((1,0,i),(1,2,k),(2,1,j))]:
            products.setdefault(out,{})[(left,right)] = value
    for g in range(3):
        for i in range(dims[g]):
            d1,d2=(1,g,i),(2,g,i)
            products.setdefault((3,g),{})[(d2,d1)] = 1
            products.setdefault((3,(g+1)%3),{})[(d1,d2)] = 1
    for out, pairs in products.items():
        actual = {}
        for (left,right),value in pairs.items():
            # Coalgebra duality reverses order. Cobar contributes (-1)^|c1|.
            first,second=right,left
            coefficient=value*((-1)**first[0])
            coefficient*=(-1 if first[0]==2 else 1)
            coefficient*=(-1 if second[0]==2 else 1)
            word=(first,second)
            actual[word]=actual.get(word,0)+coefficient
        expected={}
        if out[0]==2:
            g,index=out[1:]
            for triple,value in tensor.items():
                if triple[g]==index and value:
                    word=((1,(g+1)%3,triple[(g+1)%3]),
                          (1,(g+2)%3,triple[(g+2)%3]))
                    # The original cobar generator is minus the reverse arrow.
                    expected[word]=expected.get(word,0)-value
        else:
            vertex=out[1]
            for g in range(3):
                for i in range(dims[g]):
                    if g==vertex:
                        expected[((1,g,i),(2,g,i))]=1
                    if (g+1)%3==vertex:
                        expected[((2,g,i),(1,g,i))]=-1
        assert actual==expected, (out,actual,expected)
    return "All cyclic derivatives and loop commutators agree exactly."


def certificate(dims, tensor):
    flattening_ranks = []
    endomorphisms = []
    for middle in range(3):
        left, right = [i for i in range(3) if i != middle]
        p, q, m = dims[left], dims[right], dims[middle]
        def value(i, j, k):
            idx = [0, 0, 0]
            idx[left], idx[right], idx[middle] = i, j, k
            return tensor.get(tuple(idx), 0)
        flat = [[value(i, j, k) for k in range(m)]
                for i in range(p) for j in range(q)]
        flattening_ranks.append(rank(flat))
        equations = []
        for k, i, j in itertools.product(range(m), range(p), range(q)):
            row = [0] * (p*p+q*q)
            for l in range(p):
                row[i*p+l] += value(l, j, k)
            for l in range(q):
                row[p*p+l*q+j] -= value(i, l, k)
            equations.append(row)
        actual_rank = rank(equations)
        endomorphisms.append({"slice_axis": middle, "arrows": m,
            "dimension_vector": [p, q], "equation_shape": [m*p*q, p*p+q*q],
            "equation_rank": actual_rank,
            "endomorphism_dimension": p*p+q*q-actual_rank})
    assert flattening_ranks == list(dims)
    assert all(e["endomorphism_dimension"] == 1 for e in endomorphisms)
    return {"dimensions": dims, "flattening_ranks": flattening_ranks,
            "kronecker_certificates": endomorphisms,
            "bar_conventions":check_bar_conventions(dims,tensor),
            "frobenius_dimension": 6+2*sum(dims),
            "status": "QUADRATIC_FROBENIUS_ONLY_NOT_A_KOSZUL_CERTIFICATE",
            "tensor": [{"indices": idx, "coefficient": coefficient}
                       for idx, coefficient in sorted(tensor.items()) if coefficient]}


def sl2_tensors():
    from math import comb
    tensor = {}
    relation = 0
    for total in range(6):
        pairs = [(i, j) for i in range(3) for j in range(4) if i+j == total]
        for i, j in pairs[1:]:
            tensor[i, j, relation] = 1
            tensor[pairs[0]+(relation,)] = -1
            relation += 1
    return {"kernel_multiplication": tensor,
            "Sym5_summand": {(i, j, i+j): comb(2, i)*comb(3, j)
                for i in range(3) for j in range(4)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sl2", action="store_true")
    args = parser.parse_args()
    p, q, m, s, t = sp.symbols("p q m s t", positive=True)
    f = m*s*(q-t)-s*(p-s)-t*(q-t)
    lower = (s/p)*(1-s/p)*(m*p*q-p*p-q*q)
    assert sp.factor(f.subs(t,q*s/p)-lower) == 0
    cases = []
    for dims in [(3,3,4), (3,4,6), (4,4,7)]:
        rng = random.Random(20261024+100*dims[0]+10*dims[1]+dims[2])
        tensor = {idx: rng.randint(-3,3)
                  for idx in itertools.product(*(range(d) for d in dims))}
        cases.append(certificate(dims, tensor))
    sl2 = []
    if args.sl2:
        from path_quotients import hilbert, forced
        expected = forced((3,4,6),4)
        known = {"kernel_multiplication": [63,70,96], "Sym5_summand": [64,72,98]}
        for name, tensor in sl2_tensors().items():
            c = certificate((3,4,6),tensor)
            actual = hilbert((3,4,6),tensor,4,None)
            assert actual[:4] == expected[:4]
            assert actual[4] == known[name] and actual[4] != expected[4]
            sl2.append({"case":name, "quadratic_frobenius":c,
                        "field":"Q", "actual_hilbert":actual,
                        "expected_hilbert":expected,
                        "status":"EXACT_NONREGULAR_SPECIAL_POTENTIAL"})
    print(json.dumps({"status":"PASS", "incidence_identity":"verified",
        "examples":cases, "sl2_nonregular_examples":sl2,
        "scope":"Generic quadratic Frobenius models; no new regularity assertion."},
        indent=2))


if __name__ == "__main__":
    main()
