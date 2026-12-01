#!/usr/bin/env python3
"""Reproduce the proved existence geography, not a conjectural classifier.

YES means existence is proved by a construction; NO means nonexistence is
proved; OPEN means neither conclusion follows from the current theorems.
All arithmetic is exact. The default table enumerates reduced triples c<=20.
"""
import argparse
import csv
import json
from collections import Counter
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def invariant(a, b, c):
    return a*a + b*b + c*c - a*b*c

def valuation2(n):
    value = 0
    while n % 2 == 0:
        value += 1
        n //= 2
    return value

def elliptic(a, b, c):
    pairwise = gcd(a, b) == gcd(b, c) == gcd(c, a)
    vals = tuple(valuation2(n) for n in (a, b, c))
    return pairwise and not (vals[0] == vals[1] == vals[2] and vals[0] > 0)

def reduce_triple(a, b, c):
    if min(a, b, c) <= 0 or invariant(a, b, c) > 0:
        raise ValueError('Reduction requires positive integers with C<=0.')
    triple = tuple(sorted((a, b, c)))
    while 2*triple[2] > triple[0]*triple[1]:
        x, y, z = triple
        next_triple = tuple(sorted((x, y, x*y-z)))
        assert min(next_triple) > 0 and sum(next_triple) < sum(triple)
        triple = next_triple
    return triple

def classify(a, b, c):
    if min(a, b, c) <= 0:
        raise ValueError('Arrow counts must be positive.')
    C = invariant(a, b, c)
    if C > 0:
        return {'triple':[a,b,c], 'C':C, 'status':'NO', 'reason':'Hilbert obstruction'}
    reduced = reduce_triple(a, b, c)
    x, y, z = reduced
    pbw = z <= (x-2)*(y-2)+2
    ell = elliptic(x, y, z)
    if C == -2:
        status, reason = 'NO', 'universal (3,3,4) obstruction'
    elif C == 0:
        status, reason = 'YES', 'Markov equality'
    elif pbw or ell:
        status = 'YES'
        reason = ' and '.join(name for flag,name in ((pbw,'PBW'),(ell,'elliptic helix')) if flag)
    else:
        status, reason = 'OPEN', 'outside the proved construction regions'
    return {'triple':[a,b,c], 'reduced':list(reduced), 'C':C,
            'status':status, 'reason':reason, 'PBW_on_reduced':pbw, 'elliptic_arithmetic':ell}

def write_table(limit, destination):
    destination.mkdir(parents=True, exist_ok=True)
    rows=[]
    for a in range(3, limit+1):
        for b in range(a, limit+1):
            for c in range(b, min(limit, a*b//2)+1):
                if invariant(a,b,c)>0:
                    continue
                r=classify(a,b,c)
                rows.append({'a':a,'b':b,'c':c,'C':r['C'],'status':r['status'],
                             'PBW':r['PBW_on_reduced'],'elliptic':r['elliptic_arithmetic'],'reason':r['reason']})
    fieldnames=list(rows[0])
    for name, data in [('reduced',rows),('open',[r for r in rows if r['status']=='OPEN'])]:
        with (destination/f'{name}_c{limit}.csv').open('w', newline='', encoding='utf-8') as f:
            writer=csv.DictWriter(f,fieldnames=fieldnames)
            writer.writeheader(); writer.writerows(data)
    summary={'limit_c':limit, 'total':len(rows), 'counts':dict(Counter(r['status'] for r in rows)),
             'scope':'Reduced triples only. OPEN is not a nonexistence assertion.'}
    (destination/f'summary_c{limit}.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    return summary

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=20)
    parser.add_argument('--triple',type=int,nargs=3)
    parser.add_argument('--output',type=Path,default=ROOT/'data/numerical')
    args=parser.parse_args()
    result=classify(*args.triple) if args.triple else write_table(args.limit,args.output)
    print(json.dumps(result,ensure_ascii=False,indent=2))
