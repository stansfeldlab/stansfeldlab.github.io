import json,os,sys
import numpy as np
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S
def columns(prot,cid,mid,half):
    """Columns of oxygen rings: [x, y, z low, z high, rings, distance of the 4th oxygen, chains, backbone share]"""
    O,Or,Ob,C=[],[],[],[]
    for i,(r,a) in enumerate(prot):
        for n,x in a:
            z=x[2]-mid
            if abs(z)>half+8: continue
            e=n.lstrip('0123456789')[:1]
            if e=='O': O.append((x[0],x[1],z)); Or.append(i); Ob.append(n=='O')
            elif e in 'CNS': C.append((x[0],x[1],z))
    if len(O)<20: return []
    O,C,Or,Ob=np.array(O),np.array(C),np.array(Or),np.array(Ob); to,tc=cKDTree(O),cKDTree(C)
    # candidate middles: round each oxygen, where four are near
    lo,hi=O.min(0),O.max(0); g=[np.arange(lo[k]-1,hi[k]+1,.75) for k in (0,1)]; zs=np.arange(-half-3,half+3.1,1.5)
    P=np.array(np.meshgrid(*g,zs,indexing='ij')).reshape(3,-1).T
    d4=to.query(P,k=4,distance_upper_bound=5.0)[0][:,3]; P,d4=P[np.isfinite(d4)],d4[np.isfinite(d4)]
    if not len(P): return []
    c1=tc.query(P)[0]; k=c1>3.0; P,d4,c1=P[k],d4[k],c1[k]
    good=[]
    for p,d,c in zip(P,d4,c1):
        idx=[j for j in to.query_ball_point(p,5.0) if abs(O[j][2]-p[2])<2.0]
        v=O[idx]-p; r=np.hypot(v[:,0],v[:,1]); q=[(ri,j) for ri,j in zip(r,idx) if 1.8<ri<5.0]
        if len({Or[j] for _,j in q})<4: continue
        q.sort(); q=q[:8]; near=[j for _,j in q]
        if np.median([ri for ri,_ in q[:4]])>c+0.3: continue      # the oxygens come first, before any carbon or nitrogen
        t=np.sort(np.arctan2(O[near][:,1]-p[1],O[near][:,0]-p[0])); gap=np.diff(np.r_[t,t[0]+2*np.pi]).max()
        if gap>np.radians(135): continue
        good.append((*p,q[3][0],len({cid[Or[j]] for j in near}),float(np.mean(Ob[near])),np.degrees(gap)))
    good=np.array(good)
    if not len(good): return []
    import collections
    tr=cKDTree(good[:,:3]); lab=-np.ones(len(good),int); n=0
    for s in range(len(good)):
        if lab[s]>=0: continue
        st=[s]; lab[s]=n
        while st:
            a=st.pop()
            for b in tr.query_ball_point(good[a,:3],1.9):
                if lab[b]<0: lab[b]=n; st.append(b)
        n+=1
    out=[]
    for k in range(n):
        q=good[lab==k]; z=np.unique(q[:,2]); 
        if len(z)<3: continue
        out.append([round(float(v),2) for v in (q[:,0].mean(),q[:,1].mean(),z.min(),z.max(),len(z),q[:,3].mean(),q[:,4].max(),q[:,5].mean())])
    return sorted(out,key=lambda c:-c[4])[:4]
def acids(prot,cid,mid,half):
    """Rings of carboxylates round an open point: [x, y, z, how many, clearance, mean distance, widest gap, lysines too]"""
    A,who,K,X=[],[],[],[]
    for i,(r,a) in enumerate(prot):
        d=dict(a)
        for n,x in a: X.append((x[0],x[1],x[2]-mid))
        c=d.get('CG') if r=='ASP' else d.get('CD') if r=='GLU' else None
        if c is not None and abs(c[2]-mid)<half+10: A.append((c[0],c[1],c[2]-mid)); who.append(i)
        if r=='LYS' and 'NZ' in d: K.append((d['NZ'][0],d['NZ'][1],d['NZ'][2]-mid))
    if len(A)<3: return []
    A,X=np.array(A),np.array(X); t,tx=cKDTree(A),cKDTree(X); tk=cKDTree(np.array(K)) if K else None; best=[]
    lo,hi=A.min(0)-3,A.max(0)+3; P=np.array(np.meshgrid(*[np.arange(lo[k],hi[k]+1,1.) for k in range(3)],indexing='ij')).reshape(3,-1).T
    d3=t.query(P,k=3,distance_upper_bound=7.5)[0][:,2]; P=P[np.isfinite(d3)]
    if not len(P): return []
    c=tx.query(P)[0]-1.7; P,c=P[c>=.8],c[c>=.8]
    for p,cl in zip(P,c):
        idx=[j for j in t.query_ball_point(p,7.5) if abs(A[j][2]-p[2])<3.5]
        if len(idx)<3: continue
        v=A[idx]-p; a=np.sort(np.arctan2(v[:,1],v[:,0])); g=np.degrees(np.diff(np.r_[a,a[0]+2*np.pi]).max())
        if g>(190 if len(idx)==3 else 150): continue
        best.append([*p,len(idx),cl,np.hypot(v[:,0],v[:,1]).mean(),g,len(tk.query_ball_point(p,7.5)) if tk else 0])
    best.sort(key=lambda b:(-b[3],b[6])); out=[]
    for b in best:
        if all(np.linalg.norm(np.subtract(b[:3],o[:3]))>8 for o in out): out.append(b)
        if len(out)==4: break
    return [[round(float(v),1) for v in b] for b in out]
def one(a):
    p,src=a
    try:
        meta=json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json') or b'{}') if src!='sim' else {}
        text=S.get(S.BUCKET+p+'/'+(M.SIM if src=='sim' else S.BUILT+'/'+((meta.get('viewer') or {}).get('path') or '')))
        if not text: return p,None
        prot,named,lip,h,up,_=M.read(text.decode('utf-8','replace'))
        ca=[i for i,(_,x) in enumerate(prot) if 'CA' in dict(x)]
        import lumen
        g=lumen.units([prot[i][0] for i in ca],np.array([dict(prot[i][1])['CA'] for i in ca]),[named[i] for i in ca]); cid=['-1']*len(prot)
        for n,u in enumerate(g):
            for k in u: cid[ca[k]]=str(n)
        r=[]
        for mid,half in M.bilayers(h,up,S.shape(meta)=='double' if src!='sim' else False):
            tm={c for c in set(cid) if (lambda z:len(z) and min(z)<mid-8 and max(z)>mid+8)([dict(prot[i][1])['CA'][2] for i in ca if cid[i]==c])}
            s=S.symmetry(prot,mid,cid,tm) if len(tm)>1 else None
            r.append({'acid':acids(prot,cid,mid,half),'col':columns(prot,cid,mid,half),'axis':[round(float(v),2) for v in s[0]]+[s[1]] if s else None,'half':round(float(half),1)})
        return p,r
    except Exception as e: return p,{'err':'%s %s'%(type(e).__name__,str(e)[:90])}
if __name__=='__main__':
    n=int(sys.argv[1]); ids=open('zz/extids.txt').read().split()[n::6]
    data=json.load(open('memprotmd/data/index.json')); pend=set(data['pending']); dbl=set(json.load(open('memprotmd/data/snapshot/filters.json')).get('shape',{}).get('double') or [])
    with ProcessPoolExecutor(4) as ex:
        for p,r in ex.map(one,[(p,'ccd2md' if p in pend or p in dbl else 'sim') for p in ids]): print('RR X|%s|%s'%(p[-4:],json.dumps(r,separators=(',',':'))),flush=True)
