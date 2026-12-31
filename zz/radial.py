import sys, json, gzip, urllib.request
import numpy as np
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/%s'
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def get(u):
    b=urllib.request.urlopen(u,timeout=120).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
for pid in sys.argv[1:]:
    meta=json.loads(get(B%(pid,'metadata.json'))); t=get(B%(pid,meta['viewer']['path']))
    pa=[];la=[];names=set()
    for l in t.splitlines():
        if l[:6] not in ('ATOM  ','HETATM'): continue
        res=l[17:20].strip(); x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
        if res in AA: pa.append(x)
        else: names.add(res); la.append(x)
    pa=np.array(pa); la=np.array(la).reshape(-1,3)
    c=pa[:,:2].mean(0); r=np.linalg.norm(la[:,:2]-c,axis=1)
    print('RR',pid,'non-protein residue names',sorted(names)[:8],'lipid atoms',len(la))
    print('RR',pid,'lipid atoms by radius from the axis:',[(a,int(((r>=a)&(r<a+5)).sum())) for a in range(0,40,5)])
    zl=la[r<10][:,2]
    print('RR',pid,'z of the %d atoms within 10 A of the axis:'%len(zl), np.round(np.percentile(zl,[0,25,50,75,100]),1).tolist() if len(zl) else [])
    print('RR',pid,'protein z range',round(pa[:,2].min(),1),round(pa[:,2].max(),1))
