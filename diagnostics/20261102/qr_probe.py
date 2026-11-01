"""Frozen Float64 KKT comparison: full-rank pivoted QR, no rank truncation.

For P=0: B=W^-T A, t=W^-T g, B[:,p]=QR.
R^T y=f[p]; R x[p]=Q^T t+y; z=W^-1(Q(Q^T t+y)-t).
This is algebraically the same augmented KKT system when W^-1 is exact.
Stored Rinv is rounded; the independent audit checks the full recovered direction.
"""
import argparse
from pathlib import Path
import json
import math
import resource
import shutil
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import contextlib

p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('snapshot');p.add_argument('output',type=Path);p.add_argument('--exact-inactive-model',type=Path)
a=p.parse_args();a.output.mkdir(parents=True,exist_ok=False)
shutil.copy2(a.source/'data.json',a.output/'data.json')
data=json.loads((a.source/'data.json').read_text());s=json.loads((a.source/a.snapshot).read_text())
shutil.copy2(a.source/a.snapshot,a.output/'baseline.json')
if data['P']['nzval']:raise ValueError('Only the supplied P=0 cases are supported')
aa=data['A'];A=sp.csc_matrix((aa['nzval'],aa['rowval'],aa['colptr']),shape=(aa['m'],aa['n']))
m,original_n=A.shape;active=np.arange(original_n)
if a.exact_inactive_model:
 import sys,hashlib
 sys.path.insert(0,str(Path('work/SDPX/tools/lxz/verify').resolve()))
 from verify_reduction import exact_model
 model=exact_model(a.exact_inactive_model)
 used={j for row in model['rows'] for j,v in row.items() if j>=0 and v}
 absent=[j for j in range(model['n']) if j not in used]
 numeric=[j for j in range(original_n) if not np.any(A[:,j].data)]
 if model['n']!=original_n or absent!=numeric or any(model['objective'].get(j,0) or s['rhs']['x'][j] for j in absent):raise ValueError('inactive-column proof failed')
 active=np.array([j for j in range(original_n) if j not in set(absent)])
 (a.output/'inactive-proof.json').write_text(json.dumps(dict(model_sha256=hashlib.sha256(a.exact_inactive_model.read_bytes()).hexdigest(),original_n=original_n,removed=absent,all_affine_coefficients_and_objective_exactly_zero=True),indent=2))
 A=A[:,active]
n=len(active);q=np.array(data['q']);b=np.array(data['b']);rhs=s['rhs'];c=np.array(s['offset'])
invroot=float.fromhex('0x1.6a09e667f3bcdp-1');root=math.sqrt(2)
blocks=[];start=0
for block in s['blocks']:
 if block['kind']=='nonnegative':
  size=len(block['h']);blocks.append((start,start+size,None,np.sqrt(block['h'])));start+=size
 else:
  k=block['n'];size=k*(k+1)//2;R=np.array(block['Rinv'],dtype=np.float64).reshape(k,k,order='F')
  blocks.append((start,start+size,k,R));start+=size
if start!=m:raise ValueError('cone layout mismatch')

def transform(v,k,R,transpose):
 # Columns are vectors in native svec coordinates. All arrays are binary64.
 rows=np.array([i for j in range(k) for i in range(j+1)])
 cols=np.array([j for j in range(k) for i in range(j+1)])
 off=rows!=cols
 mats=np.zeros((v.shape[1],k,k),dtype=np.float64)
 values=v.T.copy();values[:,off]*=invroot
 mats[:,rows,cols]=values;mats[:,cols,rows]=values
 T=R.T if transpose else R
 out=(T@mats)@T.T
 packed=out[:,rows,cols];packed[:,off]*=root
 return packed.T

def winv(v,transpose):
 out=np.empty_like(v)
 for first,last,k,R in blocks:
  if k is None:out[first:last]=v[first:last]/R[:,None]
  else:out[first:last]=transform(v[first:last],k,R,transpose)
 return out

def dot(x,y):
 result=0.0
 for u,v in zip(x,y):result=math.fma(float(u),float(v),result)
 return result

begin=time.perf_counter();timers={}
with contextlib.nullcontext():
 B=np.empty((m,n),dtype=np.float64,order='F')
 for first,last,k,R in blocks:
  for col in range(0,n,64):
   panel=A[first:last,col:col+64].toarray()
   B[first:last,col:col+64]=panel/R[:,None] if k is None else transform(panel,k,R,False)
 timers['form_B']=time.perf_counter()-begin
 before=time.perf_counter();Q,R,piv=la.qr(B,mode='economic',pivoting=True,overwrite_a=True,check_finite=False)
 timers['pivoted_QR']=time.perf_counter()-before
 f=np.column_stack((-q[active],np.array(rhs['x'])[active]));g=np.column_stack((b,c-np.array(rhs['z'])))
 t=winv(g,False);projected=Q.T@t
 y=la.solve_triangular(R.T,f[piv,:],lower=True,check_finite=False)
 xp=la.solve_triangular(R,projected+y,check_finite=False)
 x=np.zeros((original_n,2));x[active[piv],:]=xp
 z=winv(Q@(projected+y)-t,True)
 tau=float(s['variables']['tau']);kap=float(s['variables']['kappa'])
 dt=(float(rhs['tau'])-float(rhs['kappa'])/tau+dot(q,x[:,1])+dot(b,z[:,1]))/(kap/tau-dot(q,x[:,0])-dot(b,z[:,0]))
 dx=np.array([math.fma(1.,u,dt*v) for u,v in zip(x[:,1],x[:,0])])
 dz=np.array([math.fma(1.,u,dt*v) for u,v in zip(z[:,1],z[:,0])])
 ds=-np.array(rhs['z'])+dt*b-A@dx[active]
 dk=-(float(rhs['kappa'])+kap*dt)/tau
 s.update(x1=x[:,1].tolist(),x2=x[:,0].tolist(),z1=z[:,1].tolist(),z2=z[:,0].tolist())
 s['direction_value'].update(x=dx.tolist(),z=dz.tolist(),s=ds.tolist(),tau=dt,kappa=dk)
 if not all(np.isfinite(v).all() for v in (x,z,dx,dz,ds)) or not math.isfinite(dk):raise ValueError('nonfinite QR direction')
 (a.output/'qr.json').write_text(json.dumps(s,allow_nan=False))
 meta=dict(kind='frozen Float64 diagnostic, not an accepted solve',precision_bits=53,
           m=m,n=n,original_n=original_n,exact_inactive_columns_removed=original_n-n,rank_truncation=False,threads=4,timers=timers,
           elapsed_seconds=time.perf_counter()-begin,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
           min_abs_Rdiag=float(abs(np.diag(R)).min()),max_abs_Rdiag=float(abs(np.diag(R)).max()))
 (a.output/'run.json').write_text(json.dumps(meta,indent=2));print(json.dumps(meta,indent=2),flush=True)
