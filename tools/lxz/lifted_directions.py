"""Rational images of original coordinate vectors through verified PSD lifts."""
from pathlib import Path
from fractions import Fraction as F
import json


def local_lifts(prepared):
    coordinate=json.loads((prepared/'coordinate-proof.json').read_text())
    kernel=json.loads((prepared/'kernel-proof.json').read_text())
    with (prepared/'original.lxz').open() as f:
        f.readline();_,_,count,_,_=map(int,f.readline().split())
        sizes=[int(f.readline().split()[0]) for _ in range(count)]
    result=[];at=0;output=0
    for side,retained in zip(sizes,coordinate['retained_coordinates']):
        if not retained:
            result.append((None,[]));continue
        record=kernel['blocks'][at];at+=1
        width=len(record['indices'])
        if not width:
            result.append((None,[]));continue
        lift=[[F(0)]*width for _ in range(side)]
        for i,row in zip(retained,record['lift']):
            lift[i]=list(map(F,row))
        result.append((output,lift));output+=1
    return result


def original_lifts(prepared):
    prepared=Path(prepared)
    result=local_lifts(prepared)
    while True:
        manifest=json.loads((prepared/'manifest.json').read_text())
        if 'facial_parent' not in manifest:
            return result
        prepared=prepared/manifest['facial_parent']
        parent=local_lifts(prepared);composed=[]
        for block,left in parent:
            if block is None or result[block][0] is None:
                composed.append((None,[]));continue
            target,right=result[block];width=len(right[0]);matrix=[]
            for row in left:
                out=[F(0)]*width
                for i,value in enumerate(row):
                    if value:
                        for j,v in enumerate(right[i]):
                            if v:
                                out[j]+=value*v
                matrix.append(out)
            composed.append((target,matrix))
        result=composed


def directions(prepared,output):
    records=[]
    for block,lift in original_lifts(prepared):
        if block is None:
            continue
        rows=list(dict.fromkeys(tuple((j,v) for j,v in enumerate(row) if v) for row in lift if any(row)))
        seen=set()
        for i,row in enumerate(rows):
            candidates=[row]
            for other in rows[:i]:
                for sign in [-1,1]:
                    combined=dict(row)
                    for j,v in other:
                        combined[j]=combined.get(j,F(0))+sign*v
                    candidates.append(tuple((j,v) for j,v in sorted(combined.items()) if v))
            for candidate in candidates:
                if not candidate:
                    continue
                leading=candidate[0][1]
                candidate=tuple((j,v/leading) for j,v in candidate)
                if candidate in seen:
                    continue
                seen.add(candidate)
                records.append(f'{block} {len(candidate)} '+' '.join(f'{j} {v}' for j,v in candidate))
    Path(output).write_text('LXZVECTORS 1\n'+str(len(records))+'\n'+'\n'.join(records)+'\n')
    return len(records)
