#!/usr/bin/env python3
"""Explicit344/444 witnesses that no uniform weight cutoff N<=7 suffices.

Vanishing uses exact modular rank certificates plus base change to Q.
Nonregularity uses a separately computed Hilbert discrepancy over Q.
No all-parameter or non-openness conclusion is drawn.
"""
import sys,json
from pathlib import Path
from certificate_io import data_path
from compressed_koszul import check_simple
from flint import fmpq
import hilbert_exact as exact_hilbert_module
exact_hilbert_module.Fraction=fmpq
from hilbert_exact import hilbert,forced

TERMS_344=[
 ((1,3,1),1),((1,2,1),-1),((1,4,3),1),((1,2,4),1),
 ((2,1,2),-1),((2,3,3),-2),((2,3,4),1),((2,4,1),-1),
 ((3,1,2),1),((3,2,3),1),((3,4,2),-1),((3,3,4),1)]

def tensor_for_hilbert(ds,T):
 if ds[0]==3:return dict(T)
 # Apply the invertible shear y1 = y1_prime + y2_prime, then permutations.
 # This makes the added x4(y1-y2)z3 term monomial and greatly reduces fill.
 U={}
 for (i,j,k),c in T.items():
  for jj in ([0,1]if j==0 else[j]):
   key=(i,jj,k);U[key]=U.get(key,0)+c
 px={3:0,0:1,1:2,2:3};pz={2:0,0:1,1:2,3:3}
 return {(px[i],j,pz[k]):c for(i,j,k),c in U.items()if c}

def main():
 out={'status':'IN_PROGRESS','prime':1009,
      'claim':'No uniform finite-weight regularity test can use a cutoff below8 for either344or444.',
      'scope':'Does not settle openness or existence of a larger uniform cutoff.',
      'cases':[]}
 for ds,terms in [((3,4,4),TERMS_344),
                  ((4,4,4),TERMS_344+[((4,1,3),1),((4,2,3),-1)])]:
  T={tuple(i-1 for i in ix):c for ix,c in terms}
  case={'dimensions':ds,'terms_one_based':terms,'negative_vanishing_through_weight':7,
        'linear_resolution_certificates':[check_simple(ds,T,s,7,1009)for s in range(3)]}
  actual=hilbert(ds,tensor_for_hilbert(ds,T),8,None)
  required=forced(ds,8)
  assert actual[:8]==required[:8]
  assert actual[8]!=required[8]
  case.update(actual_hilbert_over_Q=actual,regularity_required_hilbert=required,
              first_nonzero_negative_weight=8,status='PASS')
  out['cases'].append(case)
  data_path('weight8_witnesses.json').write_text(json.dumps(out,indent=2))
  print('PASS',ds,'all negative cohomology through7 vanishes; weight8 Hilbert',actual[8],
        'required',required[8],flush=True)
 out['status']='PASS'
 data_path('weight8_witnesses.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':main()
