import sys,subprocess,os,re,json,gzip,urllib.request,zlib,numpy as np
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
def get(u):
    b=urllib.request.urlopen(u,timeout=240).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
for a in sys.argv[1:]:
    pid,mt=a.split(':'); B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/'%pid; pub=None
    try:
        if pid=='38ki': L=open('zz/38ki.pdb').read().splitlines()
        else:
            m=json.loads(get(B+'metadata.json')); L=[l for l in get(B+'structure.pdb').splitlines() if l[:4]=='ATOM' and l[17:20] in AA]; pub=m.get('membrane')
        X=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in L]); X-=X.mean(0)
        r=np.random.default_rng(zlib.crc32(pid.encode())); Q=np.linalg.qr(r.normal(size=(3,3)))[0]; Q*=np.sign(np.linalg.det(Q)); Y=X@Q.T
        open(pid+'.pdb','w').write('\n'.join('%-6s%5d'%('ATOM',(i+1)%100000)+l[11:30]+'%8.3f%8.3f%8.3f'%tuple(y)+'  1.00  0.00' for i,(l,y) in enumerate(zip(L,Y)))+'\nEND\n')
        bb=np.array([l[12:16].strip()=='BB' for l in L]); print('RR',pid,'beads',len(L),'BB',bb.sum(),'pub',json.dumps(pub)[:200] if pub else '')
        for v in ('old','new'):
            o='o_%s_%s/'%(pid,v); t=subprocess.run([sys.executable,'%s/mempro/MemPrO.py'%v,'-f',pid+'.pdb','-o',o,'-ng','8','-ni','150','-dm','-mt_o',mt],capture_output=True,text=True)
            try:
                inf=open(o+'Rank_1/info_rank_1.txt').read(); d=float(re.search(r'only\): ([\d.]+)',inf)[1]); e=float(re.search(r'\(rel\): (\S+)',inf)[1])
                P=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(o+'Rank_1/oriented_rank_1.pdb') if l[:4]=='ATOM' and 'DUM' not in l]); 
                n=min(len(P),len(X)); A=X[:n]-X[:n].mean(0); C=P[:n]-P[:n].mean(0); U,_,V=np.linalg.svd(A.T@C); R=V.T@np.diag([1,1,np.sign(np.linalg.det(V.T@U.T))])@U.T; ang=np.degrees(np.arccos(np.clip(R[2,2],-1,1)))
                print('RR',pid,v,'sep %.1f energy %.1f tilt from published %.1f rms %.2f'%(d,e,ang,np.sqrt(((A@R.T-C)**2).sum(1).mean())),'|',' '.join(x for x in re.findall(r'(Long axis turned|Transmembrane segments turned|No pose|Rank \d+ put first)',t.stdout)),flush=True)
            except Exception as ex: print('RR',pid,v,'FAIL',repr(ex)[:100],t.stdout[-150:].replace('\n','/'),t.stderr[-200:].replace('\n','/'),flush=True)
    except Exception as ex: print('RR',pid,'ERR',repr(ex)[:200],flush=True)
