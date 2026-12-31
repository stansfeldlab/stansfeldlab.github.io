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
NA=72; ang=(np.arange(NA)+.5)*2*np.pi/NA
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
        s=np.abs(X[:,2]-mid)<hc+3; P=X[s];Pr=rv[s];Pn=RN[s];Pi=[RI[i] for i in np.nonzero(s)[0]]
        ax0=P[:,:2].mean(0); q=P[:,:2]-ax0; r=np.hypot(*q.T); th=np.arctan2(q[:,1],q[:,0])%(2*np.pi)
        zs=np.arange(-hc,hc+.1,1.5); hit=np.full((len(zs),NA),np.inf); lining={}; rad=[]; prof={}
        for k,z in enumerate(zs):
            n=np.abs(P[:,2]-mid-z)<1.7; idx=np.nonzero(n)[0]
            rad.append((r[idx]-Pr[idx]).min() if len(idx) else np.nan)
            for j in range(NA):
                d=np.abs((th[idx]-ang[j]+np.pi)%(2*np.pi)-np.pi)*r[idx]; w=idx[(d<1.7)]
                if len(w): i=w[np.argmin(r[w])]; hit[k,j]=r[i]; lining[Pi[i]]=lining.get(Pi[i],0)+1; prof.setdefault(k,[]).append(Pn[i])
        rn={Pi[i]:Pn[i] for i in range(len(Pi))}; W=sum(lining.values())
        kd=sum(KD[rn[k]]*v for k,v in lining.items())/max(W,1); chg=sum(v for k,v in lining.items() if rn[k] in('ARG','LYS','ASP','GLU'))/max(W,1)
        npl=0; frac=[]; lum=set()
        out.append('RR %s PRF%d %s'%(pid,gi+1,json.dumps([[round(float(zs[k]),1),round(float(rad[k]),1),dict(collections.Counter(prof.get(k,[])))] for k in range(len(zs))])))
        cmp=collections.Counter()
        for k,v in lining.items(): cmp[rn[k][:2]+rn[k][2]]+=v
        out.append('RR %s LIN%d %s'%(pid,gi+1,json.dumps(cmp)))
        for m in mol:
            v=L[m]; k=np.round((v[:,2]-mid+hc)/1.5).astype(int); ok=(k>=0)&(k<len(zs))
            if ok.sum()<8: continue
            v=v[ok];k=k[ok]; d=v[:,:2]-ax0; j=((np.arctan2(d[:,1],d[:,0])%(2*np.pi))/(2*np.pi/NA)).astype(int)%NA
            f=np.mean((np.hypot(*d.T)<hit[k,j])&np.isfinite(hit[k,j]))
            # inside only where protein closes most of the way round at that height
            f*=np.mean(np.isfinite(hit[k]).mean(1)>.8)
            if f>.6: npl+=1; lum.update(m.tolist())
        try: out.append(exper(pid,gi+1,X,E,RN,RI,CH,ax0,mid,hc,zs,hit,cache))
        except Exception: out.append('RR %s EXPERR %s'%(pid,traceback.format_exc()[-250:].replace(chr(10),' / ')))
        best=0
        import sys as _s; _s.path.insert(0,'.github/memprotmd'); import pore
        at=X-np.array([0,0,mid]); lp=L-np.array([0,0,mid]); le=np.array([l_e for l_e in LE])
        keep=np.array([i not in lum for i in range(len(L))]); wall=[]
        for k,z in enumerate(zs):
            q=np.where(np.isfinite(hit[k]),hit[k],0)
            for j in range(0,NA,4): wall+= [(ax0[0]+rr*np.cos(ang[j]),ax0[1]+rr*np.sin(ang[j]),z) for rr in np.arange(0,max(q[j]-1.5,.1),1.5)]
        wall=np.array(wall)
        for nm,a,b in (('asis',lp,le),('clear',lp[keep],le[keep]),('plugged',np.r_[lp[keep],wall],np.r_[le[keep],['C']*len(wall)])):
            try: w=pore.widest(at,E,a,b,19.0)
            except Exception as e: w=None; out.append('RR %s PATHERR %r'%(pid,e))
            out.append('RR %s PATH%d %s '%(pid,gi+1,nm)+('none' if not w else 'min %.2f at z %.1f, %.1f A off axis'%(w['min'],w['at'][2],float(np.hypot(w['at'][0]-ax0[0],w['at'][1]-ax0[1])))))
        out.append('RR %s MEM%d mid %.0f thick %.0f | radius min %.1f mean %.1f | wall closed %.2f | KD %.2f charged %.2f | lipids in lumen %d | side gap radius %.1f'%(pid,gi+1,mid,2*half,np.nanmin(rad),np.nanmean(rad),np.isfinite(hit).mean(),kd,chg,npl,best))
    return out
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
