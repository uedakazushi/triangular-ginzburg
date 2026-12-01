#!/usr/bin/env python3
"""Independent rational word-quotient checks of the P1-family obstruction.

Place this script beside the accompanying path_quotients.py. The theorem
for all n,m>=2 is proved by polynomial coefficient arrays, not by these
finite examples. Here we instead construct all quadratic relations and
perform exact rational elimination on successive path quotients.
"""
from path_quotients import hilbert,forced
import json


def potential(n,m):
    tensor={}
    for i in range(1,n+1):
        for j in range(m):
            k=(i-1)*m+j
            tensor[i,j,k]=1
            tensor[i-1,j+1,k]=-1
    return tensor


def main():
    cases=[]
    for n in range(2,5):
        for m in range(2,5):
            a,b,c=n+1,m+1,n*m
            actual=hilbert((a,b,c),potential(n,m),4,None)
            expected=forced((a,b,c),4)
            formula=c*c*(n+m+1)-c*(m*(m+2)+n*(n+2))+3*c
            defect=3*c-a*b
            assert actual[4][2]==formula
            assert actual[4][2]-expected[4][2]==defect
            assert defect==2*n*m-n-m-1>0
            assert actual[:4]==expected[:4]
            cases.append({'n':n,'m':m,'type':[a,b,c],
                          'exact_rational_H0_weight4_from2':actual[4][2],
                          'regularity_requirement':expected[4][2],
                          'H_minus1_dimension_by_proved_injectivity':defect,
                          'formula_agrees':True})
    print(json.dumps({'status':'PASS','field':'Q','cases':cases,
                      'scope':'Independent word-quotient checks for nine instances. The general n,m theorem is proved in the text.'},indent=2))

if __name__=='__main__':main()
