"""Plug or pore: per membrane, what lines the lumen, how wide it is, what lipid sits in it, and the widest sideways way in."""
import sys, json, gzip, urllib.request, collections, traceback
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
KD=dict(ALA=1.8,ARG=-4.5,ASN=-3.5,ASP=-3.5,CYS=2.5,GLN=-3.5,GLU=-3.5,GLY=-.4,HIS=-3.2,HSD=-3.2,HSE=-3.2,HSP=-3.2,ILE=4.5,LEU=3.8,LYS=-3.9,MET=1.9,PHE=2.8,PRO=-1.6,SER=-.8,THR=-.7,TRP=-.9,TYR=-1.3,VAL=4.2)
R={'C':1.7,'N':1.55,'O':1.52,'S':1.8}
def get(u):
    b=urllib.request.urlopen(u,timeout=240).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
double={l.split('\t')[0] for l in open('tools/memprotmd-systems/lists/double.tsv') if l[:1]!='#'}
T0=0.8; WAY=0.7; NA=72; ang=(np.arange(NA)+.5)*2*np.pi/NA
STEROL={'CLR','Y01','CHD','ERG','LAN','CLL'}
def kabsch(a,b):
    ca,cb=a.mean(0),b.mean(0); U,_,V=np.linalg.svd((a-ca).T@(b-cb)); d=np.sign(np.linalg.det(V.T@U.T)); Q=V.T@np.diag([1,1,d])@U.T
    return Q,cb-Q@ca
def chainlen(x):
    """longest run of plain sp3-like carbons: an acyl or alkyl tail"""
    if len(x)<5: return 0
    D=np.linalg.norm(x[:,None]-x[None],axis=2); A=(D<1.75)&(D>.8); deg=A.sum(1); best=0
    ok=deg<=2
    for s0 in np.nonzero(ok)[0]:
        seen={s0}; cur=s0; n=1
        while True:
            nx=[j for j in np.nonzero(A[cur]&ok)[0] if j not in seen]
            if not nx: break
            cur=nx[0]; seen.add(cur); n+=1
        best=max(best,n)
    return best
def fetch(pid):
    import gemmi
    st=gemmi.make_structure_from_block(gemmi.cif.read_string(get('https://files.rcsb.org/download/%s.cif.gz'%pid)).sole_block()); st.setup_entities()
    if st.assemblies: st.transform_to_assembly(st.assemblies[0].name,gemmi.HowToNameCopiedChain.AddNumber)
    m=st[0]; chains=[];het=[]
    for ch in m:
        p=ch.get_polymer()
        ca=[(r.name,r.sole_atom('CA').pos.tolist() if 0 else [r['CA'][0].pos.x,r['CA'][0].pos.y,r['CA'][0].pos.z],r.seqid.num) for r in p if 'CA' in r]
        if len(ca)>20: chains.append(ca)
        ids={id(r) for r in p}
        poly={(r.seqid.num,r.seqid.icode,r.name) for r in p}
        for r in ch:
            if (r.seqid.num,r.seqid.icode,r.name) in poly or r.is_water(): continue
            c=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in r if a.element.name=='C'])
            al=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in r if a.element.name!='H'])
            if len(c) and (r.name in STEROL or chainlen(c)>=5): het.append((r.name,al))
    return chains,het
def exper(pid,gi,X,E,RN,RI,CH,ax0,mid,hc,zs,hit,cache):
    import difflib,gemmi
    if 'x' not in cache:
        chains,het=fetch(pid)
        # our model's chains: CA only
        segs=[[]];prev=None
        for x,l in zip(X,cache['ca']):
            if not l: continue
            nm,c,i=l
            if prev and (c!=prev[0] or i<prev[1]): segs.append([])
            segs[-1].append((nm,x)); prev=(c,i)
        allca=np.array([x for s in segs for _,x in s]); tr=cKDTree(allca); best=None
        s0=max(segs,key=len); q=gemmi.one_letter_code([a for a,_ in s0]).upper() if 0 else [a.replace('HSD','HIS').replace('HSE','HIS').replace('HSP','HIS') for a,_ in s0]
        for c in chains:
            b=[a for a,_,_ in c]; sm=difflib.SequenceMatcher(None,b,q,autojunk=False); pa=[(i+k,j+k) for i,j,n in sm.get_matching_blocks() if n>=4 for k in range(n)]
            if len(pa)<30: continue
            Q,t=kabsch(np.array([c[i][1] for i,_ in pa]),np.array([s0[j][1] for _,j in pa]))
            y=np.array([v for cc in chains for _,v,_ in cc])@Q.T+t; d=float(np.median(tr.query(y)[0]))
            if best is None or d<best[0]: best=(d,Q,t)
        cache['x']=(best,het,chains)
    best,het,chains=cache['x']
    if best is None: return 'RR %s EXP%d nofit'%(pid,gi)
    d,Q,t=best; inside=collections.Counter(); near=0
    for n,a in het:
        v=a@Q.T+t; k=np.round((v[:,2]-mid+hc)/1.5).astype(int); ok=(k>=-2)&(k<len(zs)+2)
        if ok.sum()<4: continue
        near+=1; v=v[ok];k=np.clip(k[ok],0,len(zs)-1); w=v[:,:2]-ax0; j=((np.arctan2(w[:,1],w[:,0])%(2*np.pi))/(2*np.pi/NA)).astype(int)%NA
        h=hit[k,j]
        if np.mean((np.hypot(*w.T)<h)&np.isfinite(h))>.5: inside[n]+=1
    # where the modelled chains start: near the lumen and inside the membrane means part of the lining may be missing
    ends=[]
    for c in chains:
        x=np.array(c[0][1])@Q.T+t; r=float(np.hypot(*(x[:2]-ax0)))
        if abs(x[2]-mid)<hc+12: ends.append((c[0][2],round(r,1),round(float(x[2]-mid),1)))
    return 'RR %s EXP%d %s'%(pid,gi,json.dumps(dict(fit=round(d,2),tails=near,inside=dict(inside),ends=ends[:3],nends=len(ends))))
def look(pid):
    out=[]
    B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/%%s'%pid
    try: meta=json.loads(get(B%'metadata.json'))
    except Exception as e: return ['RR %s NOBUILD %s'%(pid,e)]
    t=get(B%meta['viewer']['path'])
    title=meta.get('title') or meta.get('name') or ''
    if not title:
        try: title=json.loads(get('https://data.rcsb.org/rest/v1/core/entry/'+pid))['struct']['title']
        except Exception: pass
    CA=[];X=[];E=[];RN=[];RI=[];CH=[];L=[];LE=[];LK=[];LP=[];names=collections.Counter()
    for l in t.splitlines():
        if l[:6] not in('ATOM  ','HETATM'): continue
        a=l[12:16].strip(); res=l[17:20].strip(); e=(l[76:78].strip() or a.lstrip('0123456789')[:1]).upper()[:1]
        if e=='H': continue
        x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
        if res in KD: X.append(x);CA.append((res,l[21],int(l[22:26])) if a=='CA' else None);E.append(e);RN.append(res);RI.append(l[17:27]);CH.append((l[21],int(l[22:26])))
        else: names[res]+=1; L.append(x);LE.append(e);LK.append(l[17:27]);LP.append(e=='P')
    X=np.array(X);L=np.array(L);LP=np.array(LP);rv=np.array([R.get(e,1.7) for e in E]);RN=np.array(RN)
    # lipids as molecules: consecutive atoms sharing a residue field
    brk=np.r_[0,np.nonzero(np.array(LK[1:])!=np.array(LK[:-1]))[0]+1,len(LK)]
    mol=[np.arange(a,b) for a,b in zip(brk[:-1],brk[1:]) if LP[a:b].any() and b-a>20]
    com=np.array([L[m].mean(0) for m in mol]); pz=np.array([L[m][LP[m]][:,2].mean() for m in mol]); up=pz>com[:,2]
    first=collections.defaultdict(lambda:9999)
    n=0; prev=None
    seg=[]
    for c,i in CH:
        if prev is None or c!=prev[0] or i<prev[1]: seg.append(i)
        prev=(c,i)
    first1=[]; pk=None
    for a,b in zip(RN,RI):
        if b!=pk: first1.append(a); pk=b
        if len(first1)>11: break
    out.append('RR %s SEQ %s'%(pid,'-'.join(first1)))
    out.append('RR %s TITLE %s | segments %d first residues %s | other %s'%(pid,title[:90],len(seg),collections.Counter(seg).most_common(3),names.most_common(4)))
    c0=X[:,:2].mean(0); far=np.linalg.norm(com[:,:2]-c0,axis=1)>np.percentile(np.linalg.norm(com[:,:2]-c0,axis=1),40)
    groups=[far]
    if pid in double:
        z=com[far][:,2]; a,b=z.min(),z.max()
        for _ in range(50):
            s=abs(z-a)<abs(z-b); a,b=z[s].mean(),z[~s].mean()
        near=abs(com[:,2]-a)<abs(com[:,2]-b); groups=[far&near,far&~near]
    cache={'ca':CA}
    for gi,g in enumerate(groups):
        top=np.median(pz[g&up]);bot=np.median(pz[g&~up]);mid=(top+bot)/2;half=(top-bot)/2;hc=half-4
        import sys as _s; _s.path.insert(0,'.github/memprotmd'); import pore
        at=X-np.array([0,0,mid]); near=np.abs(at[:,2])<hc+6; P=at[near]; Pr=rv[near]; Pn=RN[near]; Pi=[RI[q] for q in np.nonzero(near)[0]]
        rad_=np.array([pore.RADIUS.get(e,1.85) for e in np.array(E)[near]])
        pore.STEP=1.0
        lo=P.min(0)-2; hi=P.max(0)+2; gx=np.arange(lo[0],hi[0],1.);gy=np.arange(lo[1],hi[1],1.); zs=np.arange(-hc,hc+.1,1.5)
        mask=np.stack([pore.enclosed(P,gx,gy,z) for z in zs],2); W=np.argwhere(mask); pts=np.c_[gx[W[:,0]],gy[W[:,1]],zs[W[:,2]]]
        c=np.full(mask.shape,-9.); c[tuple(W.T)]=pore.clearance(pts,P,rad_)
        found=[];TT=[];taken=np.zeros(c.shape,bool)
        for T in (.8,.5,.3):
            lab,n=ndimage.label(c>=T,np.ones((3,3,3)))
            for q in range(1,n+1):
                w=np.argwhere(lab==q)
                if np.ptp(w[:,2])+1<.75*len(zs) or taken[tuple(w.T)].any(): continue
                taken[tuple(w.T)]=True; cen={}
                for k in np.unique(w[:,2]):
                    y=w[w[:,2]==k]; j=np.argmax(c[tuple(y.T)]); cen[int(k)]=(gx[y[j,0]],gy[y[j,1]],c[tuple(y[j])])
                found.append(cen);TT.append(T)
        # a way through the middle of each kind of subunit, on MemPore's finer grid
        segments(X,cache); kinds=set(); pore.STEP=.75
        for sq,xq in cache['segs']:
            inm=xq[np.abs(xq[:,2]-mid)<hc]
            if len(inm)<80 or tuple(sq) in kinds: continue
            kinds.add(tuple(sq)); own=np.linalg.norm(P[:,:2]-inm[:,:2].mean(0),axis=1)<32
            w=pore.widest(P[own],np.array(E)[near][own],np.zeros((0,3)),[],hc,axis=inm[:,:2].mean(0),reach=10.)
            if not w or w['min']<WAY: continue
            cen={}
            for (x,y,z),r0 in zip(w['path'],w['room']):
                k=int(np.clip(round((z+hc)/1.5),0,len(zs)-1))
                if k not in cen or r0>cen[k][2]: cen[k]=(x,y,r0)
            if any(np.median([np.hypot(cen[q][0]-o[q][0],cen[q][1]-o[q][1])-max(2,.8*o[q][2]) for q in cen if q in o] or [9])<3 for o in found): continue
            found.append(cen);TT.append(-1)
        pore.STEP=1.0
        # symmetry: what one subunit has, look for at the same place in its copies
        nown=len(found)
        for cen in list(found):
            ks=sorted(cen); path=np.array([[cen[k][0],cen[k][1],zs[k]+mid] for k in ks])
            for Q,t in copies(X,cache,path):
                y=path@Q.T+t; k=np.round((y[:,2]-mid+hc)/1.5).astype(int); new={}
                for (px,py,_),kk in zip(y,k):
                    if not 0<=kk<len(zs) or kk in new: continue
                    ii=np.nonzero(np.abs(gx-px)<=2.5)[0]; jj=np.nonzero(np.abs(gy-py)<=2.5)[0]
                    if not len(ii) or not len(jj): continue
                    sub=c[np.ix_(ii,jj,[kk])][:,:,0]; u,v=np.unravel_index(sub.argmax(),sub.shape)
                    if sub[u,v]>-1: new[int(kk)]=(gx[ii[u]],gy[jj[v]],float(sub[u,v]))
                if len(new)<.6*len(zs): continue
                def same(o):
                    both=[q for q in new if q in o]
                    return both and np.median([np.hypot(new[q][0]-o[q][0],new[q][1]-o[q][1])-max(2,.8*max(o[q][2],0)) for q in both])<3
                if any(same(o) for o in found): continue
                found.append(new);TT.append(0)
        Lz=L-np.array([0,0,mid])
        for li,cen in enumerate(found):
            prof=[];hits={}
            for k,(x0,y0,r0) in sorted(cen.items()):
                idx=np.nonzero(np.abs(P[:,2]-zs[k])<1.7)[0]; q=P[idx,:2]-[x0,y0]; r=np.hypot(*q.T); th=np.arctan2(q[:,1],q[:,0])%(2*np.pi); h=np.full(NA,np.inf); cc=collections.Counter()
                for j in range(NA):
                    d=np.abs((th-ang[j]+np.pi)%(2*np.pi)-np.pi)*r; w=np.nonzero(d<1.7)[0]
                    if len(w): m=w[np.argmin(r[w])]; h[j]=r[m]; cc[Pn[idx[m]]]+=1
                hits[k]=h; prof.append([round(float(zs[k]),1),round(float(r0),2),dict(cc)])
            npl=0
            for m in mol:
                v=Lz[m]; k=np.round((v[:,2]+hc)/1.5).astype(int); ok=np.array([q in cen for q in k])
                if ok.sum()<8: continue
                inn=[]
                for (x,y,_),kk in zip(v[ok],k[ok]):
                    x0,y0,_r=cen[kk]; hh=hits[kk][int((np.arctan2(y-y0,x-x0)%(2*np.pi))/(2*np.pi/NA))%NA]; inn.append(np.isfinite(hh) and np.hypot(x-x0,y-y0)<hh)
                npl+=np.mean(inn)>.6
            res=collections.Counter()
            try:
                best,het=experfit(pid,X,cache)
                if best:
                    for nm,a_ in het:
                        v=a_@best[1].T+best[2]-np.array([0,0,mid]); inn=[]
                        for x,y,z in v:
                            kk=int(np.clip(round((z+hc)/1.5),0,len(zs)-1))
                            if kk in cen and abs(z)<hc+3:
                                x0,y0,_r=cen[kk]; hh=hits[kk][int((np.arctan2(y-y0,x-x0)%(2*np.pi))/(2*np.pi/NA))%NA]; inn.append(np.isfinite(hh) and np.hypot(x-x0,y-y0)<hh)
                        if len(inn)>=4 and np.mean(inn)>.5: res[nm]+=1
            except Exception: pass
            m0=np.mean([v[:2] for v in cen.values()],0); off=float(np.hypot(*(m0-P[:,:2].mean(0))))
            out.append('RR %s LUM%d.%d %s'%(pid,gi+1,li+1,json.dumps(dict(T=TT[li],off=round(off,1),span=round(len(cen)/len(zs),2),prof=prof,built=int(npl),res=dict(res),nseg=len(seg)))))
        out.append('RR %s NLUM%d %d'%(pid,gi+1,len(found)))
    return out
def segments(X,cache):
    if 'segs' not in cache:
        segs=[[]];prev=None
        for x,l in zip(X,cache['ca']):
            if not l: continue
            if prev is not None and (l[1]!=prev[1] or l[2]<prev[2]): segs.append([])
            segs[-1].append((l[0],x)); prev=l
        cut=[]
        for g in segs:                       # copies run together as one chain: the shortest repeat of the sequence
            q=[a for a,_ in g]; n=len(q); p=next((p for p in range(20,n//2+1) if n%p==0 and q[:n-p]==q[p:]),n)
            cut+=[g[i:i+p] for i in range(0,n,p)]
        cache['segs']=[([a for a,_ in g],np.array([x for _,x in g])) for g in cut if len(g)>15]
def copies(X,cache,path):
    import difflib
    segments(X,cache)
    G=cache['segs']; d=[np.median(cKDTree(x).query(path)[0]) for _,x in G]; q=int(np.argmin(d)); sq,xq=G[q]
    for j,(sj,xj) in enumerate(G):
        if j==q: continue
        if len(sj)==len(sq) and sj==sq: pa=[(i,i) for i in range(len(sq))]
        else:
            sm=difflib.SequenceMatcher(None,sq,sj,autojunk=False); pa=[(i+k,l+k) for i,l,n in sm.get_matching_blocks() if n>=3 for k in range(n)]
            if len(pa)<.4*len(sq): continue
        A=xq[[i for i,_ in pa]];B=xj[[i for _,i in pa]]; Q,t=kabsch(A,B)
        if np.sqrt(((A@Q.T+t-B)**2).sum(1).mean())<4: yield Q,t
def experfit(pid,X,cache):
    if 'x' not in cache:
        try: exper(pid,1,X,None,None,None,None,np.zeros(2),0,15,np.arange(-15,15.1,1.5),np.full((21,NA),np.inf),cache)
        except Exception: pass
        cache.setdefault('x',(None,[],[]))
    return cache['x'][0],cache['x'][1]
def safe(p):
    try: return look(p)
    except Exception: return ['RR %s ERR %s'%(p,traceback.format_exc()[-300:].replace('\n',' / '))]
def built(p):
    k,i=p.split(':')
    try: urllib.request.urlopen(urllib.request.Request('https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/metadata.json'%i,method='HEAD'),timeout=60); return p
    except Exception: return None
if __name__=='__main__':
    dbl=[l.split('\t')[0] for l in open('tools/memprotmd-systems/lists/double.tsv') if 'gap junction' in l and l[:1]!='#']
    if len(sys.argv)>1:
        for p in sys.argv[1:]: print('\n'.join(safe(p)),flush=True)
        sys.exit()
    cand=open('zz/ids.txt').read().split()
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(16) as t: ok=[x for x in t.map(built,cand) if x]
    n=collections.Counter(); ids=[]
    for x in ok:
        k,i=x.split(':')
        if n[k]<4 and (k in n or len(n)<170) and i not in dbl+ids: ids.append(i); n[k]+=1; print('RR CLASS',k,i)
    with ProcessPoolExecutor(4) as ex:
        for o in ex.map(safe,ids,chunksize=1): print('\n'.join(o),flush=True)
