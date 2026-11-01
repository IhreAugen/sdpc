"""Find PSD exposing certificates; apply only exact-verified face equations.

Auxiliary points propose rational vectors. Neither a numerical rank cutoff
nor the auxiliary solver status can authorize a mathematical reduction.
"""
from pathlib import Path
from decimal import Decimal,localcontext
from fractions import Fraction as F
import argparse
import json
import shutil
import sys
import itertools

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'verify'))
from lxz import prepare,checked_prepared,execute,sha,write
from convert import convert
from verify_reduction import exact_model,add
from verify_exposure import verify as verify_exposure
from lifted_directions import directions


def center_input(source,output):
    p=json.loads(Path(source).read_text());a=p['A'];n,m=a['n'],a['m']
    wide=isinstance(p['q'][0],str)
    wire=lambda v:str(v) if wide else v
    indices=[];at=0
    for cone in p['cones']:
        kind,side=next(iter(cone.items()))
        if kind!='PSDTriangleConeT':
            raise ValueError('face search requires an equality-eliminated PSD model')
        indices.extend(at+j*(j+1)//2+j for j in range(side))
        at+=side*(side+1)//2
    indices.append(m)
    a['colptr'].append(a['colptr'][-1]+len(indices))
    a['rowval'].extend(indices);a['nzval'].extend(wire(1) for _ in indices)
    a['n'],a['m']=n+1,m+1
    p['q']=[wire(0)]*n+[wire(-1)];p['b'].append(wire(1))
    p['P']=dict(m=n+1,n=n+1,colptr=[0]*(n+2),rowval=[],nzval=[])
    p['cones'].append({'NonnegativeConeT':1})
    write(output,p)


def propose(model,point,denominator=64):
    """Exact affine quadratic forms of rationally proposed dual columns."""
    vectors=[];columns=[];at=0
    with localcontext() as context:
        context.prec=max(80,int(point['precision_bits']*.30103)+40)
        root2=Decimal(2).sqrt()
        for k,(side,offset) in enumerate(model['blocks']):
            z=[[Decimal(0)]*side for _ in range(side)]
            for j in range(side):
                for i in range(j+1):
                    z[i][j]=z[j][i]=Decimal(str(point['z'][at]))/(1 if i==j else root2)
                    at+=1
            seen=set()
            proposed=[]
            for j in range(side):
                # Proposal heuristics only. All returned identities below
                # are independently checked using every rational coefficient.
                if z[j][j]<Decimal('1e-7'):
                    continue
                u=tuple(F(z[i][j]/z[j][j]).limit_denominator(denominator) for i in range(side))
                if max(abs(Decimal(v.numerator)/v.denominator-z[i][j]/z[j][j]) for i,v in enumerate(u))>Decimal('1e-6'):
                    continue
                proposed.append(u)
            # A higher-rank exposing matrix can have irrational column
            # ratios even when its range has a small rational basis. Find a
            # proposed range basis; only exact trace identities can accept it.
            import mpmath as mp
            with mp.workdps(context.prec):
                matrix=mp.matrix([[mp.mpf(str(v)) for v in row] for row in z])
                remainder=matrix.copy();pivots=[]
                for _ in range(side):
                    pivot=max(range(side),key=lambda i:remainder[i,i])
                    value=remainder[pivot,pivot]
                    if value<mp.mpf('1e-7'):
                        break
                    pivots.append(pivot)
                    column=[remainder[i,pivot] for i in range(side)]
                    for i in range(side):
                        for j in range(side):
                            remainder[i,j]-=column[i]*column[j]/value
                if pivots:
                    r=len(pivots)
                    sub=mp.matrix([[matrix[i,j] for j in pivots] for i in pivots])
                    panel=mp.matrix([[matrix[i,j] for j in pivots] for i in range(side)])*mp.inverse(sub)
                    basis=[[F(str(panel[i,j])).limit_denominator(denominator) for i in range(side)] for j in range(r)]
                    close=max(abs(mp.mpf(v.numerator)/v.denominator-panel[i,j])
                              for j,u in enumerate(basis) for i,v in enumerate(u))<mp.mpf('1e-6')
                    if close:
                        if r<=4:
                            directions=itertools.product([-1,0,1],repeat=r)
                        else:
                            directions=[]
                            for i in range(r):
                                u=[0]*r;u[i]=1;directions.append(u)
                                for j in range(i):
                                    for sign in [-1,1]:
                                        u=[0]*r;u[i]=1;u[j]=sign;directions.append(u)
                        for coefficients in directions:
                            if not any(coefficients):
                                continue
                            proposed.append(tuple(sum((basis[j][i]*c for j,c in enumerate(coefficients)),F(0))
                                                  for i in range(side)))
            for u in proposed:
                if not any(u):
                    continue
                leading=next(v for v in u if v)
                u=tuple(v/leading for v in u)
                if u in seen:
                    continue
                seen.add(u)
                column={}
                for i in range(side):
                    if u[i]:
                        for q in range(side):
                            if u[q]:
                                add(column,model['rows'][offset+i*side+q],u[i]*u[q])
                vectors.append((k,u));columns.append(column)
    return vectors,columns


def exact_weights(columns):
    seen={}
    for i,column in enumerate(columns):
        if not column:
            return {i:F(1)}
        pivot=column[min(column)]
        key=tuple((j,v/pivot) for j,v in sorted(column.items()))
        if key in seen:
            old,scale=seen[key]
            if scale*pivot<0:
                total=abs(scale)+abs(pivot)
                return {old:abs(pivot)/total,i:abs(scale)/total}
        else:
            seen[key]=(i,pivot)
    # Automatic discovery supports zero and opposite quadratic forms.
    # A missing witness is explicitly unresolved, never an infeasibility test.
    return None


def attach_parent(child,parent,certificate):
    child,parent=Path(child),Path(parent)
    record=verify_exposure(parent/'kernel.lxz',child/'original.lxz',certificate)
    shutil.copytree(parent,child/'parent')
    shutil.copyfile(certificate,child/'exposure.txt')
    write(child/'exposure-verified.json',record)
    manifest=json.loads((child/'manifest.json').read_text())
    original=checked_prepared(parent)
    manifest.update(facial_parent='parent',source=original['source'],source_sha256=original['source_sha256'])
    for f in ['parent/manifest.json','exposure.txt','exposure-verified.json']:
        manifest['artifacts'][f]=sha(child/f)
    write(child/'manifest.json',manifest)
    checked_prepared(child)


def apply_face(current,step,child,proof,seconds):
    execute([ROOT/'build/lxz-prepare','expose',current/'kernel.lxz',proof,step/'augmented.lxz'],step,'expose',seconds)
    write(step/'exposure-verified.json',verify_exposure(current/'kernel.lxz',step/'augmented.lxz',proof))
    prepare(step/'augmented.lxz',child,'original',seconds)
    attach_parent(child,current,proof)
    old,new=exact_model(current/'kernel.lxz'),exact_model(child/'kernel.lxz')
    before,after=sum(n for n,_ in old['blocks']),sum(n for n,_ in new['blocks'])
    if after>=before:
        raise ValueError('exact exposure did not reduce the PSD face dimension')
    return dict(status='exact_face_verified',old_variables=old['n'],new_variables=new['n'],
                old_psd_dimension=before,new_psd_dimension=after)


def facial(prepared,out,binary,bits=256,seconds=300,threads=4,rounds=8):
    current=prepared.resolve();checked_prepared(current)
    out=out.resolve();out.mkdir(parents=True,exist_ok=False)
    history=[]
    for index in range(rounds+1):
        step=out/f'probe-{index}';step.mkdir()
        model=exact_model(current/'kernel.lxz')
        proof=step/'exposure.txt'
        count=directions(current,step/'directions.txt')
        found=False
        try:
            execute([ROOT/'build/lxz-prepare','search',current/'kernel.lxz',step/'directions.txt',proof],step,'search',seconds)
            found=True
        except RuntimeError:
            if json.loads((step/'search.run.json').read_text())['exit_code']!=3:
                raise
        if found and index<rounds:
            child=out/f'prepared-{index+1}'
            entry=dict(round=index,prepared=str(current),discovery='exact_lifted_directions',directions=count)
            entry.update(apply_face(current,step,child,proof,seconds))
            history.append(entry);current=child
            continue
        convert(current/'kernel.lxz',step/'ordinary.json',bits,'lower',seconds,'1e-12')
        center_input(step/'ordinary.json',step/'center.json')
        env=dict(__import__('os').environ,VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        try:
            execute([binary.resolve(),step/'center.json','--precision',str(bits),'--threads',str(threads),
                     '--output',step/'solution.json'],step,'native',seconds+60,env)
        except RuntimeError:
            if not (step/'solution.json').exists():
                raise
        point=json.loads((step/'solution.json').read_text())
        entry=dict(round=index,prepared=str(current),auxiliary_status=point['status'],discovery_bits=bits)
        write(step/'center-point.json',dict(x=point['x'][:model['n']]))
        try:
            execute([ROOT/'build/lxz-prepare','positive',current/'kernel.lxz',step/'center-point.json'],step,'positive',seconds)
            entry['status']='exact_positive_center'
            history.append(entry)
            result=dict(status='exact_positive_center',final_prepared=str(current),rounds=history)
            write(out/'face-summary.json',result)
            return result
        except RuntimeError:
            pass
        if point['status']!='Solved':
            entry['status']='auxiliary_incomplete'
            history.append(entry)
            result=dict(status='interior_unresolved',final_prepared=str(current),rounds=history)
            write(out/'face-summary.json',result)
            return result
        selected=None
        for denominator in [64,1024,1000000]:
            vectors,columns=propose(model,point,denominator)
            weights=exact_weights(columns)
            if weights:
                selected=(vectors,weights)
                break
        if selected is None or index==rounds:
            entry['status']='no_exact_exposure_found'
            history.append(entry)
            result=dict(status='interior_unresolved',final_prepared=str(current),rounds=history)
            write(out/'face-summary.json',result)
            return result
        vectors,weights=selected
        lines=['LXZEXPOSE 1',str(len(weights))]
        for i,weight in weights.items():
            k,u=vectors[i];lines.append(f'{k} {weight} '+' '.join(map(str,u)))
        proof.write_text('\n'.join(lines)+'\n')
        child=out/f'prepared-{index+1}'
        entry.update(apply_face(current,step,child,proof,seconds))
        history.append(entry);current=child
    raise RuntimeError('unreachable face-search loop')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('prepared',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--binary',type=Path,required=True);ap.add_argument('--bits',type=int,default=256)
    ap.add_argument('--seconds',type=float,default=300);ap.add_argument('--threads',type=int,default=4)
    a=ap.parse_args()
    result=facial(a.prepared,a.output,a.binary,a.bits,a.seconds,a.threads)
    print(json.dumps(result,indent=2))
    sys.exit(0 if result['status']=='exact_positive_center' else 2)
