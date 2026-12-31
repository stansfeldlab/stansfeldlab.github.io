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
    X=[];E=[];RN=[];RI=[];CH=[];L=[];LK=[];LP=[];names=collections.Counter()
    for l in t.splitlines():
        if l[:6] not in('ATOM  ','HETATM'): continue
        a=l[12:16].strip(); res=l[17:20].strip(); e=(l[76:78].strip() or a.lstrip('0123456789')[:1]).upper()[:1]
        if e=='H': continue
        x=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
        if res in KD: X.append(x);E.append(e);RN.append(res);RI.append(l[17:27]);CH.append((l[21],int(l[22:26])))
        else: names[res]+=1; L.append(x);LK.append(l[17:27]);LP.append(e=='P')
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
    for gi,g in enumerate(groups):
        top=np.median(pz[g&up]);bot=np.median(pz[g&~up]);mid=(top+bot)/2;half=(top-bot)/2;hc=half-4
        s=np.abs(X[:,2]-mid)<hc+3; P=X[s];Pr=rv[s];Pn=RN[s];Pi=[RI[i] for i in np.nonzero(s)[0]]
        ax0=P[:,:2].mean(0); q=P[:,:2]-ax0; r=np.hypot(*q.T); th=np.arctan2(q[:,1],q[:,0])%(2*np.pi)
        zs=np.arange(-hc,hc+.1,1.5); hit=np.full((len(zs),NA),np.inf); lining={}; rad=[]
        for k,z in enumerate(zs):
            n=np.abs(P[:,2]-mid-z)<1.7; idx=np.nonzero(n)[0]
            rad.append((r[idx]-Pr[idx]).min() if len(idx) else np.nan)
            for j in range(NA):
                d=np.abs((th[idx]-ang[j]+np.pi)%(2*np.pi)-np.pi)*r[idx]; w=idx[(d<1.7)]
                if len(w): i=w[np.argmin(r[w])]; hit[k,j]=r[i]; lining[Pi[i]]=lining.get(Pi[i],0)+1; 
        rn={Pi[i]:Pn[i] for i in range(len(Pi))}; W=sum(lining.values())
        kd=sum(KD[rn[k]]*v for k,v in lining.items())/max(W,1); chg=sum(v for k,v in lining.items() if rn[k] in('ARG','LYS','ASP','GLU'))/max(W,1)
        npl=0; frac=[]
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
            if f>.6: npl+=1
        # sideways way in, within the greasy part of the bilayer
        st=1.0; lo=ax0-45; gx=np.arange(lo[0],lo[0]+90,st);gy=np.arange(lo[1],lo[1]+90,st);gz=np.arange(-hc,hc+.1,st)+mid
        G=np.stack(np.meshgrid(gx,gy,gz,indexing='ij'),-1).reshape(-1,3); c=np.full(len(G),9.)
        for u in np.unique(rv):
            m=(rv==u)&(np.abs(X[:,2]-mid)<hc+12); d,_=cKDTree(X[m]).query(G,distance_upper_bound=9+u); c=np.minimum(c,d-u)
        c=c.reshape(len(gx),len(gy),len(gz)); rr=np.hypot(gx[:,None]-ax0[0],gy[None]-ax0[1])
        seed=(rr<5)[:,:,None]&np.ones(c.shape,bool); edge=np.zeros(c.shape,bool); edge[:2]=edge[-2:]=True; edge[:,:2]=edge[:,-2:]=True
        best=0
        for p in np.arange(.4,6.1,.2):
            lab,_=ndimage.label(c>=p,np.ones((3,3,3))); a=set(np.unique(lab[seed]))-{0}; b=set(np.unique(lab[edge]))-{0}
            if a&b: best=p
            else: break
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
    cand=['cring:9vks']+open('zz/ids.txt').read().split()
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(16) as t: ok=[x for x in t.map(built,cand) if x]
    n=collections.Counter(); ids=[]
    for x in ok:
        k,i=x.split(':')
        if n[k]<8 and i not in dbl+ids: ids.append(i); n[k]+=1; print('RR CLASS',k,i)
    with ProcessPoolExecutor(4) as ex:
        for o in ex.map(safe,ids+dbl): print('\n'.join(o),flush=True)
