import sys,os,json,subprocess,gzip,collections
import numpy as np
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path[:0]=['tools/memprotmd-systems','tools/memprotmd-layout']
import saved_pose as sp, layout
R=os.environ['GITHUB_REPOSITORY']
for r in ('52379979051','52379982727'):
    subprocess.run(['gh','run','download',r,'-R',R,'-n','systems','-D','runs/'+r],check=True)
print('RR sel',subprocess.run([sys.executable,'tools/memprotmd-systems/select_entries.py','runs','sel.json','--core'],capture_output=True,text=True).stdout.replace('\n',' / '))
print('RR held',open('held.tsv').read().replace('\n',' / '), open('sel.json').read().replace('\n',''))
def sysinfo(path):
    ca,p=[],[]
    for l in open(path):
        if l[:4] in('ATOM','HETA'):
            n=l[12:16].strip()
            if n=='CA' and l[17:20] not in('CAL','CA '): ca.append([float(l[k:k+8]) for k in(30,38,46)])
            elif n in('P','P1','P3'): p.append(float(l[46:54]))
    ca=np.array(ca); p=np.array(p); m=np.median(p); m=(np.median(p[p>m])+np.median(p[p<=m]))/2
    return ca,m
def cmp(a,b):
    (A,ma),(B,mb)=a,b
    if len(A)!=len(B): return len(A),len(B)
    P,Q=A-A.mean(0),B-B.mean(0); u,_,vt=np.linalg.svd(P.T@Q); d=np.sign(np.linalg.det(u@vt)); r=u@np.diag([1,1,d])@vt
    rm=np.sqrt(((P@r-Q)**2).sum(1).mean()); n=np.array([0,0,1.])@r
    return 'rmsd %.2f angle %.1f height %.1f vs %.1f'%(rm,np.degrees(np.arccos(np.clip(n[2],-1,1))),A[:,2].mean()-ma,B[:,2].mean()-mb)
for i in ('11xy','2ic8'):
    f=sp.download(i,'ccd2md/dppc',lambda d,p:p if p=='structure.pdb' else None); open(i+'.pdb','wb').write(f['structure.pdb'])
    pub=sysinfo(i+'.pdb')
    e=Path('runs/52379979051/out'); k='pdb_0000'+i
    print('RR new',i,cmp(sysinfo(e/'pdb'/k/'ccd2md/physiological/structure.pdb'),pub))
    m=json.loads((e/'pdb'/k/'ccd2md/physiological/metadata.json').read_text())
    print('RR meta',i,m['status'],m.get('pose'),m['membrane']['built_lipids'],m['mempro_orientation_vs_mempro_dataset'],len(m['files']),m['software'],m['viewer'])
    m.update(status='validated',validation='passed')
    layout.check_dataset(e/'pdb'/k,k,'ccd2md/physiological',m,True); print('RR check ok',i)
e=Path('runs/52379982727/out/pdb/pdb_00002ic8/ccd2md')
print('RR old-way',cmp(sysinfo(e/'physiological/structure.pdb'),sysinfo(e/'dppc/structure.pdb')),'| today dppc v published',cmp(sysinfo(e/'dppc/structure.pdb'),pub))
ids=[l.split('\t')[0][8:] for l in open('zz/entries.tsv')][1:]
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
print('RR ids',' '.join(f'{i}:{v[1]}' for i,v in got.items() if v[0]=='ok'))
