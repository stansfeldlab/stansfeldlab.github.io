import sys,glob,os,subprocess; sys.path.insert(0,'zz')
from kinall import g,ids
import sidecheck as S, kincheck as K, numpy as np
from concurrent.futures import ThreadPoolExecutor
def leaf(t):
    k=[];h=[]
    for l in t.splitlines():
        if l[:4] in('ATOM','HETA') and l[17:20] not in S.AA and l[12:16].strip()[:1]=='P' and l[17:20] in('KLA','POP','CAR','CDL','PVP','PVG'): (k if l[17:20]=='KLA' else h).append(float(l[46:54]))
    return np.array(k),np.array(h)
def test(path):
    t=open(path).read(); k,h=leaf(t)
    if not len(k) or not len(h): return 'noleaf %d %d'%(len(k),len(h))
    s=1 if np.median(k)>np.median(h) else -1; c=(np.median(k)+np.median(h))/2; seq,x=S.ca(path); z=(x[:,2]-c)*s; gap=(np.median(k)-np.median(h))*s
    br=[0]+[i+1 for i in range(len(x)-1) if np.linalg.norm(x[i+1]-x[i])>12]+[len(x)]
    # chains: runs of crossings; a break over 12 A may be a missing loop, so join pieces and ask for the end of the last strand before a piece that starts afresh
    ends=[];cur=0;last=None;n=0
    side=0; cross=[]
    for i,v in enumerate(z):
        q=1 if v>7 else -1 if v<-7 else 0
        if q and side and q!=side: cross.append((i,q))
        if q: side=q
    # barrels: groups of crossings spaced < 60 residues
    grp=[];
    for i,q in cross:
        if grp and i-grp[-1][-1][0]<70 and not any(grp[-1][-1][0]<b<=i for b in br[1:-1] if 0): grp[-1].append((i,q))
        else: grp.append([(i,q)])
    big=max(grp,key=len) if grp else []
    return 'gap=%.0f sd=%.0f/%.0f cross=%d last=%s end=%.0f bulk=%d/%d'%(gap,k.std(),h.std(),len(big),'peri' if big and big[-1][1]<0 else 'LPS',z[-1],(z>20).sum(),(z<-20).sum())
if __name__=='__main__':
    with ThreadPoolExecutor(16) as ex: L=[i for i,s in ex.map(g,ids) if s]
    for i in L: print('RR',i,test('w/%s.pdb'%i),flush=True)
    os.makedirs('n',exist_ok=True)
    for i in '9p1u 6y47 1bh3 3por 2y0h 2y0l 7tt6 8us2 9fwb 9fwz 9fy9'.split():
        subprocess.run(['gh','run','download','52180719663','-R',os.environ['GITHUB_REPOSITORY'],'-n','build-%s-gram_negative_outer'%i,'-D','n/'+i],capture_output=True)
        f=glob.glob('n/%s/**/%s.pdb'%(i,i),recursive=True)
        if not f: print('RN',i,'not ready'); continue
        j=[x for x in glob.glob('n/%s/**/kincheck.json'%i,recursive=True)]
        kin={'1bh3':'1h6s 1prn 2prn 5prn','3por':'2por','6y47':'5m9b 5nc3','2y0h':'3t0s','2y0l':'3t20','7tt6':'7ri4 7tt0 5ljo','9p1u':'5ljo 28jq','9fwb':'9fw9','9fwz':'9fw9','9fy9':'9fw9'}.get(i,'').split()
        r=[]
        for q in kin:
            if not os.path.exists('w/%s.pdb'%q): continue
            nz,m=K.chain_normal(f[0],'w/%s.pdb'%q); r.append('%s:%s/%d'%(q,None if nz is None else round(nz*K.lps_side(open('w/%s.pdb'%q).read()),2),m))
        print('RN',i,test(f[0]),'kin',r,flush=True)
