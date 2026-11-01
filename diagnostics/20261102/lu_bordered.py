"""Frozen first 17759 augmented KKT: Float64 SuperLU with pivoting, no shift."""
from pathlib import Path
import json,math,resource,shutil,time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
r=Path(__file__).resolve().parent;out=r/'lu-bordered17759';out.mkdir(exist_ok=False)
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
column=sp.csc_matrix(np.r_[q,-b][:,None]);zero=sp.csc_matrix((n+m,1))
last=sp.csc_matrix(np.r_[q,b][None,:]);lastzero=sp.csc_matrix((1,n+m))
tau=float(s['variables']['tau']);kap=float(s['variables']['kappa'])
J=sp.bmat([[K,column,zero],[last,sp.csc_matrix((1,1)),sp.csc_matrix([[1.]])],[lastzero,sp.csc_matrix([[kap]]),sp.csc_matrix([[tau]])]],format='csc')
rhsall=np.r_[f[:,1],g[:,1],-rhs['tau'],-rhs['kappa']]
start=time.perf_counter();factor=splu(J,permc_spec='COLAMD',diag_pivot_thresh=1.,options={'Equil':True});point=factor.solve(rhsall)
C=J.tocsr();weights=np.r_[1/(float(d['c'])*np.array(d['d'])),1/np.array(d['e']),1,1]
def error(v):
 residual=np.array([float(rhsall[i])-math.fsum(float(a)*float(v[j]) for a,j in zip(C.data[C.indptr[i]:C.indptr[i+1]],C.indices[C.indptr[i]:C.indptr[i+1]])) for i in range(J.shape[0])])
 return residual,float(np.max(np.abs(residual*weights)))
residual,norm=error(point);history=[norm]
for _ in range(3):
 trial=point+factor.solve(residual);rtrial,ntrial=error(trial)
 if ntrial>=norm:break
 point,residual,norm=trial,rtrial,ntrial;history.append(norm)
elapsed=time.perf_counter()-start
dx,dz=point[:n],point[n:n+m];dt,dk=map(float,point[-2:]);ds=-np.array(rhs['z'])+dt*b-A@dx
# The old two-RHS columns remain in the snapshot only for provenance; they are not used.
x=np.column_stack((s['x2'],s['x1']));z=np.column_stack((s['z2'],s['z1']))
s['method']='direct coupled HSD border; legacy column fields are not used'
s.update(x1=x[:,1].tolist(),x2=x[:,0].tolist(),z1=z[:,1].tolist(),z2=z[:,0].tolist());s['direction_value'].update(x=dx.tolist(),z=dz.tolist(),s=ds.tolist(),tau=dt,kappa=dk)
(out/'bordered.json').write_text(json.dumps(s,allow_nan=False));info=dict(precision_bits=53,factor_and_solve_seconds=elapsed,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,L_nnz=factor.L.nnz,U_nnz=factor.U.nnz,regularization=0,native_weighted_residual_history=history,kind='frozen diagnostic, not an accepted solve');(out/'run.json').write_text(json.dumps(info,indent=2));print(json.dumps(info,indent=2))
