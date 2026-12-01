#!/usr/bin/env python3
"""Reproduce the refined characteristic-zero weight8 cohomology for344.

The potential is hardcoded in verify_weight8_witnesses.py; no search files
or parameter samples are used. Path endpoints are indexed 0, 1, 2.
"""
import json
from certificate_io import data_path
from verify_weight8_witnesses import TERMS_344,check_simple,hilbert,forced

def main():
 T={tuple(i-1 for i in ix):c for ix,c in TERMS_344}
 ds=(3,4,4)
 record={'status':'IN_PROGRESS','dimensions':list(ds),'terms_one_based':TERMS_344,
         'prime':1009,'weight8_other_simples':[check_simple(ds,T,s,8,1009)for s in [0,2]]}
 try:
  check_simple(ds,T,1,8,1009)
 except AssertionError as error:
  assert error.args[0]==('nonlinear syzygy degree n+1',1,7,836,840)
  record['weight8_modular_defect']={'simple':1,'homological_degree':7,'internal_weight':8,
      'image_rank':836,'kernel_dimension':840,'defect':4,
      'higher_off_diagonal_groups_vanish':True}
 else:raise AssertionError('The expected weight8 defect was absent')
 actual=hilbert(ds,T,8,None);required=forced(ds,8)
 assert actual[:8]==required[:8]
 assert actual[8]==[760,1200,764]and required[8]==[760,1200,760]
 record.update(status='PASS',actual_hilbert_over_Q=actual,required_hilbert=required,
               nonzero_negative_cohomology_at_weight8={'degree':-1,'start':2,'end':1,'dimension':4},
               other_negative_cohomology_at_weight8_vanishes=True)
 data_path('344_weight8_refined.json').write_text(json.dumps(record,indent=2))
 print('PASS: H^-1_weight8,2to1 has dimension4; other negative cohomology at weight8 vanishes.')

if __name__=='__main__':main()
