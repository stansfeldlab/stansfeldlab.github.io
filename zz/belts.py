"""Do a structure's membrane helices form one belt or two, stacked along their common direction? Author's assembly 1."""
import urllib.request,itertools,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, gemmi
KD=dict(ILE=4.5,VAL=4.2,LEU=3.8,PHE=2.8,CYS=2.5,MET=1.9,ALA=1.8,GLY=-.4,THR=-.7,SER=-.8,TRP=-.9,TYR=-1.3,PRO=-1.6,HIS=-3.2,GLU=-3.5,GLN=-3.5,ASP=-3.5,ASN=-3.5,LYS=-3.9,ARG=-4.5,MSE=1.9)
def helices(ca,names):
    n=len(ca); ok=np.zeros(n,bool)
    for i in range(n-3):
        if all(np.linalg.norm(ca[i+k+1]-ca[i+k])<4.2 for k in range(3)) and 4.4<np.linalg.norm(ca[i+3]-ca[i])<6.2: ok[i:i+4]=True
    out=[]; i=0
    while i<n:
        if not ok[i]: i+=1; continue
        j=i
        while j+1<n and ok[j+1] and np.linalg.norm(ca[j+1]-ca[j])<4.2: j+=1
        h=np.array([KD.get(x,0) for x in names[i:j+1]]); L=j-i+1
        if L>=16:
            w=min(L,19); m=[h[k:k+w].mean() for k in range(L-w+1)]; k=int(np.argmax(m))
            if m[k]>1.0:
                p=ca[i+k:i+k+w]; d=p[-4:].mean(0)-p[:4].mean(0); out.append((p.mean(0),d/np.linalg.norm(d)))
        i=j+1
    return out
def strands(ca):
    """middles of the extended runs of 10 or more residues"""
    n=len(ca); ok=np.zeros(n,bool)
    for i in range(n-2):
        if all(np.linalg.norm(ca[i+k+1]-ca[i+k])<4.2 for k in range(2)) and 6.0<np.linalg.norm(ca[i+2]-ca[i])<7.4: ok[i:i+3]=True
    out=[]; i=0
    while i<n:
        if not ok[i]: i+=1; continue
        j=i
        while j+1<n and ok[j+1] and np.linalg.norm(ca[j+1]-ca[j])<4.2: j+=1
        if j-i>=9 and np.linalg.norm(ca[j]-ca[i])>2.6*(j-i): out.append(ca[i:j+1].mean(0))
        i=j+1
    return out
def one(line):
    g,i=line.split()
    try:
        s=urllib.request.urlopen('https://files.rcsb.org/download/%s-assembly1.cif'%i.upper(),timeout=90).read().decode()
        st=gemmi.make_structure_from_block(gemmi.cif.read_string(s).sole_block()); H=[]; nc=0; E=[]
        for ch in st[0]:
            r=[(x.name,x['CA'][0].pos.tolist()) for x in ch if x.find_atom('CA','*',gemmi.Element('C'))]
            if len(r)<20: continue
            nc+=1; E+=strands(np.array([x[1] for x in r])) if g=='B' else []; H+=helices(np.array([x[1] for x in r]),[x[0] for x in r])
        if len(H)<4: return 'Y|%s|%s|%d|%d|few helices'%(g,i,nc,len(H))
        c=np.array([h[0] for h in H]); d=np.array([h[1] for h in H]); w,v=np.linalg.eigh(d.T@d); n=v[:,-1]; order=np.sqrt(w[-1]/len(d))
        z=np.sort(c@n); gaps=np.diff(z); best=None
        for k in range(1,len(z)-1):                       # the split with the least scatter within the two belts
            a,b=z[:k+1],z[k+1:]
            if len(b)<2: continue
            sc=np.sqrt((((a-a.mean())**2).sum()+((b-b.mean())**2).sum())/len(z))
            if best is None or sc<best[0]: best=(sc,b.mean()-a.mean(),len(a),len(b),gaps[k])
        sc,sep,na,nb,gap=best
        # stacked, not side by side: the belts overlap when seen along the normal
        q=c-np.outer(c@n,n); lo=(c@n)<=np.sort(c@n)[na-1]; off=np.linalg.norm(q[lo].mean(0)-q[~lo].mean(0)); two=sep>=40 and min(na,nb)>=.9*max(na,nb) and sc<=6 and order>=.85 and gap>15 and off<30; near=sep>=35 and min(na,nb)>=.7*max(na,nb) and gap>12 and sc<=9
        return 'Y|%s|%s|%d|%d|%s|sep %.0f scatter %.1f gap %.0f belts %d/%d offset %.0f order %.2f'%(g,i,nc,len(H),'TWO' if two else 'near' if near else 'one',sep,sc,gap,na,nb,off,order)+(' strands '+' '.join('%d:%d'%(a,b) for a,b in zip(*np.unique(((np.array(E)@n-np.median(c@n))//20*20).astype(int),return_counts=True))) if E else '')
    except Exception as e: return 'Y|%s|%s|0|0|error %s'%(g,i,str(e)[:60])
k,m=map(int,sys.argv[1:3])
with ThreadPoolExecutor(8) as ex:
    for l in ex.map(one,open('zz/ids.txt').read().split('\n')[:-1][k::m]): print(l,flush=True)
