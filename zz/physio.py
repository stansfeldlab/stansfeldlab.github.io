import sys,os,json,subprocess,gzip,collections
import numpy as np
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path[:0]=['tools/memprotmd-systems','tools/memprotmd-layout']
import saved_pose as sp, layout
R=os.environ['GITHUB_REPOSITORY']
ids=[l.split('\t')[0][8:].strip() for l in open('zz/entries.tsv')][1:]
def one(i):
    try: m=json.loads(sp.fetch(f'{sp.BUCKET}pdb_0000{i}/mempro/metadata.json'))
    except Exception as x: return ('none',)
    if m['status']!='validated': return (m['status'],)
    return ('ok',int(((m.get('build') or {}).get('run') or '0').split('/')[-1]),m['software'].get('mempro'),m['software'].get('ccd2md'))
with ThreadPoolExecutor(32) as p: got=dict(zip(ids,p.map(one,ids)))
c=collections.Counter()
for v in got.values(): c[(v[0],)+tuple(v[2:])]+=1
print('RR survey',c)
runs=sorted(v[1] for v in got.values() if v[0]=='ok'); T=int(os.environ.get('T','0')); 
print('RR runs',len(runs),runs[0],runs[-1]); 
import bisect
json.dump({i:v[1] for i,v in got.items() if v[0]=='ok'},open('m.json','w'))
T=51936353754; phys={l.split('\t')[0] for l in open('tools/memprotmd-systems/lists/physiological.tsv')}
ok={i:v[1] for i,v in got.items() if v[0]=='ok'}
print('RR old',sum(r<T for r in ok.values()),'new',sum(r>=T for r in ok.values()),'old in physio list',sum(r<T for i,r in ok.items() if i in phys),'new in list',sum(r>=T for i,r in ok.items() if i in phys))
0 and print('RR ids',' '.join(f'{i}:{v[1]}' for i,v in got.items() if v[0]=='ok'))
