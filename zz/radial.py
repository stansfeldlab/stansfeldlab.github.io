import sys, json, gzip, urllib.request
import numpy as np
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def get(u):
    b=urllib.request.urlopen(u,timeout=180).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
for pid in sys.argv[1:]:
    for kind in ('ccd2md','memprotmd'):
        B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/%s/dppc/%%s'%(pid,kind)
        try: meta=json.loads(get(B%'metadata.json'))
        except Exception as e: print('RR',pid,kind,'no build',e); continue
        t=get(B%meta['viewer']['path'])
        pa=[];la=[];lres={}
        for l in t.splitlines():
            if l[:6] not in ('ATOM  ','HETATM'): continue
            res=l[17:20].strip(); x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
            if res in AA: pa.append(x)
            else: la.append(x); lres.setdefault(l[17:27],[]).append(x)
        pa=np.array(pa); la=np.array(la).reshape(-1,3)
        c=pa[:,:2].mean(0); r=np.linalg.norm(la[:,:2]-c,axis=1)
        print('RR',pid,kind,'file',meta['viewer']['path'],'protein atoms',len(pa),'other atoms',len(la))
        print('RR',pid,kind,'by radius',[(a,int(((r>=a)&(r<a+5)).sum())) for a in range(0,45,5)])
        inner=[k for k,v in lres.items() if np.linalg.norm(np.array(v)[:,:2]-c,axis=1).mean()<15]
        print('RR',pid,kind,'molecules whose centre is within 15 A of the axis:',len(inner),sorted({k[:3] for k in inner}))
        print('RR',pid,kind,'protein z',round(pa[:,2].min(),1),round(pa[:,2].max(),1))
