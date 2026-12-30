import sys,os,json,glob,base64,io,gzip; sys.path[:0]=['.github/memprotmd','tools/memprotmd-weekly']
import numpy as np, snapshot as S, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
def text(p):
    b=open(p,'rb').read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
def rd(t,ok):
    X=[];B=[]
    for l in t.splitlines():
        if l[:4] in('ATOM','HETA') and ok(l): X.append((float(l[30:38]),float(l[38:46]),float(l[46:54]))); B.append(float(l[60:66] or 0))
    return np.array(X).reshape(-1,3),np.array(B)
for m in sorted(glob.glob('sys/**/ccd2md/dppc/metadata.json',recursive=True)):
    e=m[:-len('ccd2md/dppc/metadata.json')]; i=e.rstrip('/').split('_')[-1][-4:]; meta=json.loads(text(m)); d=e+'ccd2md/dppc/'
    print('RR',i,'files',sorted(os.path.relpath(p,e) for p in glob.glob(e+'**',recursive=True) if os.path.isfile(p))[:60])
    mem=meta.get('membrane'); print('RR',i,'status',meta.get('status'),'membrane',json.dumps(mem)[:600])
    print('RR',i,'pose',text(d+'build/posecheck.json')[:600])
    bend=tuple((mem or {}).get('curvature') or (0.0,0.0)); two=(mem or {}).get('membranes')==2; view=(meta.get('viewer') or {}).get('path')
    try:
        o=S.table(text(d+view),text(d+'build/author-map.tsv'),text(d+(meta.get('coordinate_target') or 'structure.pdb')),bend=bend,double=two)
        print('RR',i,'th',o['th'],'pore',str(o.get('pore'))[:200]); [print('RR',i,'chain',a['id'],a['copies'],a['tm_alpha'],a['tm_beta'],a['type']) for a in o['chains'][:20]]
    except Exception as x: print('RR',i,'snapshot failed',type(x).__name__,x)
    fig,ax=plt.subplots(3,2,figsize=(9,12)); ca=lambda l:l[12:16].strip()=='CA' and l[17:20]!='DUM'
    for k,(p,n) in enumerate((('mempro/web.pdb','MemPrO'),('memprod/web.pdb','MemPrOD'),('ccd2md/dppc/'+view,'CCD2MD'))):
        if not os.path.exists(e+p): print('RR',i,'no',p); continue
        t=text(e+p); X,_=rd(t,ca); M,b=rd(t,(lambda l:l[17:20]=='DUM') if k<2 else (lambda l:l[12:16].strip()=='P' and l[17:21].strip()=='DPPC'))
        for a in (0,1):
            A=ax[k][a]; A.scatter(X[:,a],X[:,2],s=1,c='#c98a00'); s=np.abs(M[:,1-a])<20
            A.scatter(M[s,a],M[s,2],s=5,c=b[s] if k==1 else '#2a5db0',cmap='RdBu_r' if k==1 else None,**({'vmin':-8,'vmax':8} if k==1 else {})); A.set_aspect('equal'); A.set_title(f'{i.upper()} {n}, {"xy"[a]}',fontsize=8)
    plt.tight_layout(); b=io.BytesIO(); fig.savefig(b,format='jpg',dpi=80,pil_kwargs={'quality':70}); t=base64.b64encode(b.getvalue()).decode()
    for n in range(0,len(t),20000): print(f'D|{i}|{n//20000}|{t[n:n+20000]}')
