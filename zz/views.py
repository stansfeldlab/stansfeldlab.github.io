import sys,os,json,glob,base64,io; sys.path[:0]=['tools/memprotmd-views','.github/memprotmd','tools/memprotmd-weekly']
import numpy as np, curved, snapshot as S, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
i,d=sys.argv[1:3]; f=lambda *p: (glob.glob(os.path.join(d,'**',*p),recursive=True) or [None])[0]
info,ori=f('info_rank_1.txt'),f('oriented_rank_1.pdb')
import web_views
e=f'v/pdb/x{i}'; os.makedirs(e,exist_ok=True)
for q in ('mempro','memprod','ccd2md/dppc'): os.makedirs(e+'/'+q,exist_ok=True)
sysf=[p for p in glob.glob(d+f'/**/{i}.pdb',recursive=True)][0]
v,r=web_views.build_views('x'+i,e,f(i+'-prepared.pdb'),ori,info,[p for p in glob.glob(d+'/**/Deformations/Deformations.pdb',recursive=True)][0],sysf,None)
print('RR',i,'views',{k:r[k] for k in r if k not in('ccd2md_dppc',)}); c=curved.curvature(info); print('RR',i,'curvature',c)
def rd(p,t):
    X=[];B=[]
    for l in open(p):
        if l[:4] in('ATOM','HETA') and t(l): X.append((float(l[30:38]),float(l[38:46]),float(l[46:54]))); B.append(float(l[60:66] or 0))
    return np.array(X),np.array(B)
try:
    o=S.table(open(e+'/ccd2md/dppc/web.pdb').read(),open(f(i+'-author-map.tsv')).read(),open(sysf).read(),bend=c,double='membranes' in r)
    print('RR',i,'th',o['th']); [print('RR',i,'chain',a['id'],a['copies'],a['tm_alpha'],a['tm_beta'],a['type']) for a in o['chains'][:14]]
except Exception as x: print('RR',i,'snapshot failed',type(x).__name__,x)
fig,ax=plt.subplots(3,2,figsize=(9,12)); ca=lambda l:l[12:16].strip()=='CA' and l[17:20]!='DUM'
for k,(p,n) in enumerate((('mempro','MemPrO'),('memprod','MemPrOD'),('ccd2md/dppc','CCD2MD'))):
    X,_=rd(e+f'/{p}/web.pdb',ca); M,b=rd(e+f'/{p}/web.pdb',(lambda l:l[17:20]=='DUM') if k<2 else (lambda l:l[12:16].strip()=='P' and l[17:21].strip()=='DPPC'))
    for a in (0,1):
        A=ax[k][a]; A.scatter(X[:,a],X[:,2],s=1,c='#c98a00'); s=np.abs(M[:,1-a])<20
        q=A.scatter(M[s,a],M[s,2],s=5,c=b[s] if k==1 else '#2a5db0',cmap='RdBu_r' if k==1 else None,**({'vmin':-8,'vmax':8} if k==1 else {})); A.set_aspect('equal'); A.set_title(f'{i.upper()} {n}, {"xy"[a]}',fontsize=8)
plt.tight_layout(); b=io.BytesIO(); fig.savefig(b,format='jpg',dpi=80,pil_kwargs={'quality':70}); t=base64.b64encode(b.getvalue()).decode()
for n in range(0,len(t),20000): print(f'D|{i}|{n//20000}|{t[n:n+20000]}')
