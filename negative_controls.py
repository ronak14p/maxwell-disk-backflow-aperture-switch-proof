"""Mutate live mathematical inputs and require the specified rejection."""
from pathlib import Path
from copy import deepcopy
import json
import runpy

root = Path(__file__).resolve().parent
source = json.loads((root.joinpath('cover.json')).read_bytes())

def reject(label,expected,fn,*args):
    try:
        fn(*args)
    except ValueError as exc:
        if str(exc)!=expected:
            raise
        print('REJECT',label,'|',expected)
        return
    raise RuntimeError('accepted '+label)

for file in ('verify.py','crosscheck.py'):
    print(file)
    mod = runpy.run_path(str(root.joinpath(file)))
    first = file=='verify.py'
    name = 'wide' if first else 'pairs'
    fn = mod['cover' if first else 'inspect']
    for label,index,value,reason in (
            ('gap',0,1,'coverage'),
            ('empty row',1,0,'coverage' if first else 'format'),
            ('wrong sector',2,0,'separator'),
            ('tail exposed',3,1,'separator'),
            ('separator too high',3,10**16,'lower bound'),
            ('separator too low',3,10**15,'upper bound')):
        obj = deepcopy(source)
        obj[name][0][index] = value
        reject(label,reason,fn,obj)
    for j,what in enumerate(('center','cutoff step','radius step')):
        for sign in (1,-1):
            if first:
                table = [list(row) for row in mod['data']]
                table[j][0] += sign*100
                local = mod['local']
            else:
                table = {m:list(row) for m,row in mod['observations'].items()}
                table[-3][j] += sign*100
                local = mod['neighborhood']
            reject(what+(' high' if sign>0 else ' low'),
                   'lower bound' if sign>0 else 'upper bound',local,table)
    print('12/12 rejected')
