"""Independently verify the exact column quotient, then cold-solve and audit."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,hashlib
R=Path(__file__).resolve().parent;out=R/'quotient-test2';out.mkdir(exist_ok=False)
sys.path.insert(0,str(R.parent/'SDPX/tools/lxz/verify'));from verify_reduction import exact_model
sys.path.insert(0,str(R.parent/'SDPX/tools/lxz'));from audit import audit
sys.path.insert(0,str(R.parent/'lxz-kkt-20261101'));import run as runner
runner.ROOT=out;prepared=R.parent/'lxz-20261031/preparedtest2';model=exact_model(prepared/'kernel.lxz')
survey=json.loads((R/'exact-column-survey.json').read_text());pairs=[(j,k,F(r)) for j,k,r in survey['exact_proportional_columns']]
columns=[{} for _ in range(model['n'])]
for i,row in enumerate(model['rows']):
 for j,v in row.items():
  if j>=0 and v:columns[j][i]=v
unused=[j for j,c in enumerate(columns) if not c];drop=set(unused)|{j for j,_,_ in pairs}
for j,k,r in pairs:
 if k in drop or columns[j].keys()!=columns[k].keys() or any(v!=r*columns[k][i] for i,v in columns[j].items()):raise ValueError('exact affine identity failed')
 if model['objective'].get(j,0)!=r*model['objective'].get(k,0):raise ValueError('objective identity failed')
if any(model['objective'].get(j,0) for j in unused):raise ValueError('inactive objective')
keep=[j for j in range(model['n']) if j not in drop]
proof=dict(model_sha256=hashlib.sha256((prepared/'kernel.lxz').read_bytes()).hexdigest(),original_n=model['n'],reduced_n=len(keep),unused=unused,pairs=[(j,k,str(r)) for j,k,r in pairs],
 full_to_reduced='u[k] = x[k] + sum(r_j*x[j] for removed j with representative k)',
 reduced_to_full='x[keep]=u; x[removed]=0',
 all_affine_coefficient_identities_and_objective_independently_verified=True)
(out/'proof.json').write_text(json.dumps(proof,indent=2))
source=R.parent/'lxz-kkt-20261101/test2-condensed-53.json';data=json.loads(source.read_text());A=data['A'];raw=[];rows=[];ptr=[0]
for j in keep:
 lo,hi=A['colptr'][j:j+2];raw+=A['nzval'][lo:hi];rows+=A['rowval'][lo:hi];ptr.append(len(raw))
A.update(n=len(keep),colptr=ptr,rowval=rows,nzval=raw);data['q']=[data['q'][j] for j in keep];data['P'].update(n=len(keep),m=len(keep),colptr=[0]*(len(keep)+1))
target=out/'compact.json';target.write_text(json.dumps(data));print(json.dumps({'variables':len(keep),'unused':len(unused),'proportional':len(pairs)}),flush=True)
record=runner.run(target,'cold',53,690,R.parent/'lxz-kkt-20261101/sdpx-fixed',4);folder=out/'runs/cold'
if (folder/'solution.json').exists():
 s=json.loads((folder/'solution.json').read_text());x=[0.]*model['n']
 for j,v in zip(keep,s['x']):x[j]=v
 s['x']=x;s['exact_quotient_reconstruction']=proof['reduced_to_full'];point=folder/'original-coordinate-point.json';point.write_text(json.dumps(s));check=audit(prepared,point,'1e-7',diagnostic=s['status']!='Solved');(folder/'audit.json').write_text(json.dumps(check,indent=2));record['original_audit']=check
(out/'result.json').write_text(json.dumps(record,indent=2));print(json.dumps({'status':record.get('status'),'native_seconds':record.get('native_seconds'),'audit_metrics':record.get('original_audit',{}).get('metrics'),'accepted':record.get('original_audit',{}).get('passed')},indent=2))
