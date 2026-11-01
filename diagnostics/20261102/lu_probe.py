"""Frozen first 17759 augmented KKT: Float64 SuperLU with pivoting, no shift."""
from pathlib import Path
import json,math,resource,shutil,time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
r=Path(__file__).resolve().parent;out=r/'lu17759';out.mkdir(exist_ok=False)
source=r.parent/'lxz-kkt-20261101/directions/control17759'
shutil.copy2(source/'data.json',out/'data.json');d=json.loads((source/'data.json').read_text());s=json.loads((source/'first.json').read_text());shutil.copy2(source/'first.json',out/'baseline.json')
aa=d['A'];A=sp.csc_matrix((aa['nzval'],aa['rowval'],aa['colptr']),shape=(aa['m'],aa['n']));m,n=A.shape
h=[]
for b in s['blocks']:
 if b['kind']=='nonnegative':h.extend(b['h']);continue
 k=b['n'];G=np.array(b['G']).reshape(k,k,order='F');diag=np.diag(G).copy()
 if np.any(np.triu(G,1)):raise ValueError('this small diagnostic only supports the captured diagonal H')
 h.extend(diag[i]*diag[j] for j in range(k) for i in range(j+1))
K=sp.bmat([[None,A.T],[A,-sp.diags(h)]],format='csc');q=np.array(d['q']);b=np.array(d['b']);rhs=s['rhs']
f=np.column_stack((-q,np.array(rhs['x'])));g=np.column_stack((b,np.array(s['offset'])-np.array(rhs['z'])))
start=time.perf_counter();factor=splu(K,permc_spec='COLAMD',diag_pivot_thresh=1.,options={'Equil':True});v=factor.solve(np.vstack((f,g)));elapsed=time.perf_counter()-start
x,z=v[:n],v[n:]
def dot(a,b):
 t=0.
 for u,v in zip(a,b):t=math.fma(float(u),float(v),t)
 return t
tau=float(s['variables']['tau']);kap=float(s['variables']['kappa']);dt=(rhs['tau']-rhs['kappa']/tau+dot(q,x[:,1])+dot(b,z[:,1]))/(kap/tau-dot(q,x[:,0])-dot(b,z[:,0]))
dx=np.array([math.fma(1.,u,dt*v) for u,v in zip(x[:,1],x[:,0])]);dz=np.array([math.fma(1.,u,dt*v) for u,v in zip(z[:,1],z[:,0])]);ds=-np.array(rhs['z'])+dt*b-A@dx;dk=-(rhs['kappa']+kap*dt)/tau
s.update(x1=x[:,1].tolist(),x2=x[:,0].tolist(),z1=z[:,1].tolist(),z2=z[:,0].tolist());s['direction_value'].update(x=dx.tolist(),z=dz.tolist(),s=ds.tolist(),tau=dt,kappa=dk)
(out/'lu.json').write_text(json.dumps(s,allow_nan=False));info=dict(precision_bits=53,factor_and_solve_seconds=elapsed,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,L_nnz=factor.L.nnz,U_nnz=factor.U.nnz,regularization=0,kind='frozen diagnostic, not an accepted solve');(out/'run.json').write_text(json.dumps(info,indent=2));print(json.dumps(info,indent=2))
