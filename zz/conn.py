import json,os,sys
import numpy as np
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,'.github/memprotmd'); sys.path.insert(0,'zz')
import memplug as M, snapshot as S, lumen as L, pore, oxy
def facing(path,room,X,E):
    """At each point of a path: [z, radius, atoms facing it, how many are O, N, carboxylate O or not]"""
    t=cKDTree(X); out=[]
    for p,r in zip(path,room):
        i=np.array(t.query_ball_point(p,max(r,0)+1.7+1.0),int)
        if not len(i): continue
        # first met looking out: nothing nearer in the same direction
        v=X[i]-p; d=np.linalg.norm(v,axis=1); u=v/np.maximum(d,.1)[:,None]; o=np.argsort(d); keep=[]
        for k in o:
            if all(u[k]@u[j]<.8 for j in keep): keep.append(k)
        e=E[i[keep]]; out.append([round(float(p[2]),1),round(float(r),1),len(e),int((e=='O').sum()+(e=='X').sum()),int((e=='N').sum()),int((e=='X').sum())])
    return out
def one(a):
    p,src=a
    try:
        meta=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json') or b'{}') if src!='sim' else {}
        text=S.get(S.BUCKET+p+'/'+(M.SIM if src=='sim' else S.BUILT+'/'+((meta.get('viewer') or {}).get('path') or '')))
        if not text: return p,None
        prot,named,lip,h,up,_=M.read(text.decode('utf-8','replace'))
        ca=[i for i,(_,x) in enumerate(prot) if 'CA' in dict(x)]
        g=L.units([prot[i][0] for i in ca],np.array([dict(prot[i][1])['CA'] for i in ca]),[named[i] for i in ca]); cid=['-1']*len(prot)
        for n,u in enumerate(g):
            for k in u: cid[ca[k]]=str(n)
        res=[]
        for mid,half in M.bilayers(h,up,S.shape(meta)=='double' if src!='sim' else False):
            tm={c for c in set(cid) if (lambda z:len(z) and min(z)<mid-8 and max(z)>mid+8)([dict(prot[i][1])['CA'][2] for i in ca if cid[i]==c])}
            X,E,el=[],[],[]
            for r,at in prot:
                for n,x in at:
                    e=n.lstrip('0123456789')[:1]
                    X.append((x[0],x[1],x[2]-mid)); el.append(e); E.append('X' if n in('OD1','OD2') and r=='ASP' or n in('OE1','OE2') and r=='GLU' else e)
            X,E=np.array(X),np.array(E); cand=[]
            s=S.symmetry(prot,mid,cid,tm) if len(tm)>1 else None
            if s and s[1]>2: cand.append(('sym%d'%s[1],s[0],(3.,6.)))
            for c in oxy.columns(prot,cid,mid,half)[:2]:
                if c[3]-c[2]>=3: cand.append(('oxy',(c[0],c[1]),(4.,)))
            for c in oxy.acids(prot,cid,mid,half)[:2]:
                if c[3]>=4: cand.append(('acid',(c[0],c[1]),(4.,)))
            z=lambda x:(x[0],x[1],x[2]-mid)
            found=L.judge([(r,[(a,z(x)) for a,x in at]) for r,at in prot],[],half,cid)[0]; seen=set()
            for f in found:
                if f['is']!='narrow' and f['r']>=3 and f['kin'] not in seen and len(seen)<4:
                    seen.add(f['kin']); w=np.array(f['way'])
                    cand.append(('lumen',tuple(np.median(w[:,:2],axis=0)),(5.,),[round(f['r'],1),round(f['core'],2),sum(q['kin']==f['kin'] for q in found)],w))
            out=[]
            for c in cand:
                near=np.hypot(X[:,0]-c[1][0],X[:,1]-c[1][1])<34
                rec={'k':c[0],'at':[round(float(v),1) for v in c[1][:2]]}
                if c[0]=='lumen':
                    w=c[4]; rec['v']=c[3]; rec['own']=facing(w[:,:3],w[:,3],X[near],E[near])
                best=None
                for reach in c[2]:
                    w=pore.widest(X[near],np.array(el)[near],np.zeros((0,3)),[],half+4,axis=c[1],reach=reach,lowest=-1.7)
                    if w and (best is None or w['min']>best['min']+.5): best=w
                if best: rec['path']=facing(np.array(best['path']),np.array(best['room']),X[near],E[near]); rec['min']=round(float(best['min']),2)
                out.append(rec)
            res.append({'half':round(float(half),1),'c':out})
        return p,res
    except Exception as e: return p,{'err':'%s %s'%(type(e).__name__,str(e)[:90])}
if __name__=='__main__':
    n=int(sys.argv[1]); ids=open('zz/extids.txt').read().split()[n::8]
    data=json.load(open('memprotmd/data/index.json')); pend=set(data['pending']); dbl=set(json.load(open('memprotmd/data/snapshot/filters.json')).get('shape',{}).get('double') or [])
    with ProcessPoolExecutor(4) as ex:
        for p,r in ex.map(one,[(p,'ccd2md' if p in pend or p in dbl else 'sim') for p in ids]): print('RR X|%s|%s'%(p[-4:],json.dumps(r,separators=(',',':'))),flush=True)
