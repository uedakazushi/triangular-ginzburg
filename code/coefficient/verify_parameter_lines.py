"""Characteristic-zero certificates for two entirely nonregular affine lines.

All coefficient arithmetic is exact in Q(q). Hilbert dimensions at the
generic point are lower bounds at EVERY specialization, including parameters
where pivot denominators vanish. No sampling is used for this implication.
"""
import sys,json,time,heapq,argparse
from pathlib import Path
from certificate_io import data_path
HERE=Path(__file__).resolve().parent
from flint_rational_function import RF,ZERO,ONE,Q
from flint import fmpz_poly

TERMS=[
 ((1,3,1),1),((1,2,1),-1),((1,4,3),1),((1,2,4),1),
 ((2,1,2),-1),((2,3,3),-Q),((2,3,4),1),((2,4,1),-1),
 ((3,1,2),1),((3,2,3),1),((3,4,2),-1),((3,3,4),1)]
PIVOTS=set()
PIVOT_COEFFICIENTS=set()

def tensor(which,parameter=Q):
 raw={tuple(i-1 for i in ix):(-parameter if c==-Q else RF(c))for ix,c in TERMS}
 U={}
 if which=='344':
  for(i,j,k),co in raw.items():
   for ii in([2,1]if i==2 else[i]):
    ix=(ii,j,k);U[ix]=U.get(ix,ZERO)+co
  px={2:0,0:1,1:2};pz={1:0,0:1,2:2,3:3}
  return{(px[i],j,pz[k]):co for(i,j,k),co in U.items()if co}
 raw[3,0,2]=ONE;raw[3,1,2]=-ONE
 for(i,j,k),co in raw.items():
  for jj in([0,1]if j==0 else[j]):
   ix=(i,jj,k);U[ix]=U.get(ix,ZERO)+co
 px={3:0,0:1,1:2,2:3};pz={2:0,0:1,1:2,3:3}
 return{(px[i],j,pz[k]):co for(i,j,k),co in U.items()if co}

def relations(ds,T):
 result=[]
 for d in range(3):
  rels=[]
  for k in range(ds[(d+2)%3]):
   rels.append({(ix[d],ix[(d+1)%3]):c for ix,c in T.items()if ix[(d+2)%3]==k})
  result.append(rels)
 return result

def quotient(rows,ncols):
 rs={i:{j:RF(v)for j,v in row.items()if v}for i,row in enumerate(rows)}
 rs={i:r for i,r in rs.items()if r}
 incidence=[set()for _ in range(ncols)];heap=[]
 for i,r in rs.items():
  for j in r:incidence[j].add(i)
  heapq.heappush(heap,(len(r),i))
 pivots=[]
 while rs:
  while True:
   size,i=heapq.heappop(heap)
   if i in rs and size==len(rs[i]):break
  row=rs.pop(i)
  pivot=min(row,key=lambda j:(len(incidence[j]),row[j].complexity(),j))
  lead=row[pivot]
  PIVOTS.add(str(lead.num));PIVOTS.add(str(lead.den))
  PIVOT_COEFFICIENTS.add(tuple(map(int,lead.num.coeffs())))
  PIVOT_COEFFICIENTS.add(tuple(map(int,lead.den.coeffs())))
  row={j:v/lead for j,v in row.items()}
  for j in row:incidence[j].remove(i)
  for other in sorted(incidence[pivot]):
   rr=rs[other];scale=rr[pivot]
   for j,v in row.items():
    old=rr.get(j,ZERO);value=old-scale*v
    if value:
     rr[j]=value
     if not old:incidence[j].add(other)
    else:
     if old:incidence[j].remove(other)
     rr.pop(j,None)
   if rr:heapq.heappush(heap,(len(rr),other))
   else:del rs[other]
  assert not incidence[pivot]
  pivots.append((pivot,row))
 pivset={j for j,_ in pivots};free=[j for j in range(ncols)if j not in pivset]
 normal=[None]*ncols
 for idx,j in enumerate(free):normal[j]={idx:ONE}
 for j,row in reversed(pivots):
  out={}
  for k,c in row.items():
   if k==j:continue
   assert normal[k]is not None
   for ell,v in normal[k].items():
    v=out.get(ell,ZERO)-c*v
    if v:out[ell]=v
    else:out.pop(ell,None)
  normal[j]=out
 return free,normal

def hilbert_single(ds,T,N,start):
 rels=relations(ds,T);dims=[1,ds[start]]
 mult=[None,[{j:ONE}for j in range(ds[start])]]
 records=[]
 for n in range(2,N+1):
  tick=time.monotonic()
  ft=(start+n-2)%3;st=(ft+1)%3;fc=ds[ft];sc=ds[st]
  prev=mult[n-1];rows=[]
  for u in range(dims[n-2]):
   for rel in rels[ft]:
    row={}
    for(x,y),co in rel.items():
     for v,val in prev[u*fc+x].items():
      col=v*sc+y;row[col]=row.get(col,ZERO)+co*val
    rows.append(row)
  nc=dims[n-1]*sc
  free,normal=quotient(rows,nc)
  dims.append(len(free));mult.append(normal)
  rec={'weight':n,'rows':len(rows),'columns':nc,'dimension':len(free),'seconds':time.monotonic()-tick}
  records.append(rec);print(rec,flush=True)
 return dims,records

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--type',choices=['344','444'],default='344');ap.add_argument('--output')
 args=ap.parse_args();which=args.type
 if which=='344':
  ds=(3,4,4);start=2;expected=[1,4,8,17,48,84,161,440,760];actual_last=764
 else:
  ds=(4,4,4);start=0;expected=[1,4,12,33,88,232,609,1596,4180];actual_last=4184
 tick=time.monotonic()
 actual,records=hilbert_single(ds,tensor(which),8,start)
 assert actual[:8]==expected[:8]
 assert actual[8]==actual_last>expected[8]
 out={'status':'PASS','dimensions':ds,'field':'Q(q)','start_vertex':start,'actual':actual,'required':expected,
      'pivot_polynomials_in_variable_x':sorted(PIVOTS),'records':records,'seconds':time.monotonic()-tick,
      'claim':'Every complex specialization is nonregular, by upper semicontinuity of the weight8 Jacobian component.',
      'scope':'This family cannot exhibit arbitrary delay. It does not decide openness of the entire potential space.'}
 if which=='344':
  # Every nonconstant pivot factor has a root among these five rational values.
  known_factors=[fmpz_poly(c)for c in([0,1],[-1,1],[1,1],[1,2],[2,1])]
  for coefficients in PIVOT_COEFFICIENTS:
   remainder=fmpz_poly(list(coefficients))
   for factor in known_factors:
    while remainder.degree()>0 and not(remainder%factor):remainder=remainder//factor
   assert remainder.degree()==0,('unaccounted pivot factor',coefficients,remainder)
  out['generic_chart_exception_set']=['0','1','-1','-1/2','-2']
  out['generic_pivot_factor_check']='PASS: only q,q-1,q+1,2q+1,q+2 occur up to constants'
  out['generic_pivot_coefficient_arrays']=sorted(PIVOT_COEFFICIENTS)
  fibers=[]
  for value,last in[(ZERO,764),(ONE,784),(-ONE,800),(-ONE/2,764),(RF(-2),764)]:
   hd,rec=hilbert_single(ds,tensor(which,value),8,start)
   assert hd[-1]==last
   fibers.append({'parameter':str(value),'actual':hd,'records':rec})
  out['exceptional_fibers']=fibers
  out['all_parameter_dimension_formula']={'q=-1':800,'q=1':784,'all_other_complex_q':764}
  out['seconds_including_exceptional_fibers']=time.monotonic()-tick
 dest=Path(args.output)if args.output else data_path('parameter_line_'+which+'.json')
 dest.write_text(json.dumps(out,indent=2)+'\n');print('PASS',which,actual,flush=True)

if __name__=='__main__':main()
