"""Exact inactive-coordinate proof, paired Float64 runs, and original-model audits."""
from pathlib import Path
import hashlib,json,sys
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R.parent/'SDPX/tools/lxz/verify'))
from verify_reduction import exact_model
sys.path.insert(0,str(R.parent/'SDPX/tools/lxz'))
from audit import audit
sys.path.insert(0,str(R.parent/'lxz-kkt-20261101'))
import run as runner
root=R/'empty-columns';root.mkdir(exist_ok=False);runner.ROOT=root
prepared=R.parent/'lxz-20261031/preparedtest2';model=exact_model(prepared/'kernel.lxz')
active={j for row in model['rows'] for j,v in row.items() if j>=0 and v}
inactive=[j for j in range(model['n']) if j not in active]
if any(model['objective'].get(j,0) for j in inactive):raise ValueError('objective uses inactive coordinate')
source=R.parent/'lxz-kkt-20261101/test2-condensed-53.json';data=json.loads(source.read_text());A=data['A'];old_n=A['n']
numeric=[j for j in range(old_n) if not any(A['nzval'][A['colptr'][j]:A['colptr'][j+1]])]
if numeric!=inactive or data['P']['nzval']:raise ValueError('exact/numeric inactive columns differ')
keep=[j for j in range(old_n) if j not in set(inactive)]
proof=dict(original_n=old_n,reduced_n=len(keep),removed=inactive,all_affine_and_objective_coefficients_exactly_zero=True,reconstruction='x[keep]=u; x[removed]=0',kernel_sha256=hashlib.sha256((prepared/'kernel.lxz').read_bytes()).hexdigest(),input_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
(root/'proof.json').write_text(json.dumps(proof,indent=2))
raw=[];rows=[];cols=[0]
for j in keep:
 lo,hi=A['colptr'][j:j+2];raw+=A['nzval'][lo:hi];rows+=A['rowval'][lo:hi];cols.append(len(raw))
data['A'].update(n=len(keep),colptr=cols,rowval=rows,nzval=raw);data['q']=[data['q'][j] for j in keep];data['P'].update(n=len(keep),m=len(keep),colptr=[0]*(len(keep)+1))
target=root/'compact.json';target.write_text(json.dumps(data));binary=R.parent/'lxz-kkt-20261101/sdpx-fixed';records=[]
for name,path in [('original',source),('compact',target)]:
 record=runner.run(path,name,53,690,binary,4);folder=root/'runs'/name
 if (folder/'solution.json').exists():
  s=json.loads((folder/'solution.json').read_text())
  if name=='compact':
   old=[0.]*old_n
   for j,v in zip(keep,s['x']):old[j]=v
   s['x']=old;s['service_experiment_reconstruction']=proof['reconstruction']
  point=folder/'original-coordinate-point.json';point.write_text(json.dumps(s))
  check=audit(prepared,point,'1e-7',diagnostic=s['status']!='Solved');(folder/'diagnostic-audit.json').write_text(json.dumps(check,indent=2));record['original_audit']=check
 records.append(record)
(root/'comparison.json').write_text(json.dumps(records,indent=2));print(json.dumps([dict(status=x.get('status'),native_seconds=x.get('native_seconds'),audit=x.get('original_audit')) for x in records],indent=2))
