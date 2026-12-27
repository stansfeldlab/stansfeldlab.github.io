import sys,json,csv,io
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'.github/memprotmd'); sys.path.insert(0,'zz'); import snapshot as S
from ref import opm
W=json.load(open('zz/w.json')); pend=json.load(open('memprotmd/data/index.json'))['pending']
def one(a):
    p,w=a
    try:
        b=S.BUCKET+p+'/'; prot,lip=S.read_system(S.get(b+S.BUILT+'/web.pdb').decode()); mid,th,up=S.bilayer(lip)
        P=np.array([x for _,_,n,x in lip if n=='P']); isup=np.array([u for (_,_,n,_),u in zip(lip,up) if n=='P']); U,L=P[isup],P[~isup]
        ca=np.array([dict(a).get('CA',(np.nan,)*3) for _,a in prot]); ok=np.isfinite(ca[:,0])
        o=dict(p=p,w=w,spread=round(float((np.std(U[:,2])+np.std(L[:,2]))/2),1))
        if w=='new': return o
        z=np.full(len(ca),np.nan); hu=U[cKDTree(U[:,:2]).query(ca[ok][:,:2],k=6)[1]][:,:,2].mean(1); hl=L[cKDTree(L[:,:2]).query(ca[ok][:,:2],k=6)[1]][:,:,2].mean(1)
        z[ok]=ca[ok][:,2]-(hu+hl)/2; g=ca[:,2]-mid
        am=list(csv.DictReader(io.StringIO(S.get(b+S.BUILT+'/build/author-map.tsv').decode()),delimiter='\t')); key=[(m['auth_asym_id'],m['auth_seq_id']+(m['pdbx_PDB_ins_code'] or '').strip('?. ')) for m in am]
        O=opm(p)
        if O:
            idx={}; [idx.setdefault(k,i) for i,k in enumerate(key)]
            k=[(O[q],z[i],g[i]) for q,i in idx.items() if q in O and np.isfinite(O[q]) and np.isfinite(z[i])]; x,y,h=np.array(k).T; s=np.sign(np.corrcoef(x,h)[0,1]); c=np.abs(x)<20
            o['local']=round(float(np.median(np.abs(x-s*y)[c])),1); o['flat']=round(float(np.median(np.abs(x-s*h)[c])),1)
        return o
    except Exception as e: return dict(p=p,w=w,err=str(e)[:80])
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,list(W.items())+[(p,'new') for p in pend],chunksize=4))
    for w in('CCD2MD looks wrong','unclear','simulation looks wrong','agree','new'):
        g=[r for r in R if r['w']==w and 'spread' in r]; s=np.array([r['spread'] for r in g]); q=[r for r in g if 'local' in r]
        print('RR',w,len(g),'spread median %.1f'%np.median(s),'>6:',int((s>6).sum()),'>10:',int((s>10).sum()),'| OPM n',len(q),*(['flat %.1f local %.1f'%(np.median([r['flat'] for r in q]),np.median([r['local'] for r in q])),'local>4:',sum(r['local']>4 for r in q),'flat>4:',sum(r['flat']>4 for r in q)] if q else []))
    print('RR bad',json.dumps([(r['p'][-4:],r['spread'],r.get('flat'),r.get('local')) for r in R if r['w'].startswith('CCD') and 'spread' in r]))
    print('RR newcurved',json.dumps(sorted([(r['spread'],r['p'][-4:]) for r in R if r['w']=='new' and r.get('spread',0)>8],reverse=True)))
