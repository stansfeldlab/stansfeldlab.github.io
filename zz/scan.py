"""MemPrO's energy for every entry with a published CCD2MD build; the pose too where the energy is not clearly negative. Read only."""
import glob,os,re,sys,tempfile,itertools
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path[:0]=['tools/memprotmd-systems','tools/memprotmd-weekly']
from saved_pose import fetch,BUCKET
import insertion,posecheck
ids=sorted(os.path.basename(f)[:-5] for f in glob.glob('memprotmd/data/snapshot/pdb_*.json'))
def axis(txt):
    """order and tilt (deg) of the best rotation axis relating two chains"""
    ch={}
    for l in txt.split('\n'):
        if l[:4]=='ATOM' and l[12:16].strip()=='BB': ch.setdefault(l[21],[]).append((l[17:20],float(l[30:38]),float(l[38:46]),float(l[46:54])))
    best=None; cs=[c for c in ch.values() if len(c)>=30]
    for a,b in list(itertools.combinations(cs,2))[:60]:
        if abs(len(a)-len(b))>0.02*len(a) or len(a)!=len(b) or sum(x[0]==y[0] for x,y in zip(a,b))<.95*len(a): continue
        p,q=(np.array([x[1:] for x in c]) for c in (a,b)); p0,q0=p-p.mean(0),q-q.mean(0)
        u,_,vt=np.linalg.svd(p0.T@q0); d=np.sign(np.linalg.det(u@vt)); r=(u@np.diag([1,1,d])@vt).T
        rms=np.sqrt(((p0@r.T-q0)**2).sum(1).mean()); ang=np.degrees(np.arccos(np.clip((np.trace(r)-1)/2,-1,1)))
        if rms>2.5 or ang<20: continue
        w,v=np.linalg.eig(r); ax=np.real(v[:,np.argmin(abs(w-1))]); t=np.degrees(np.arccos(min(1,abs(ax[2])/np.linalg.norm(ax))))
        rise=abs(np.dot(q.mean(0)-p.mean(0),ax))
        if rise>8: continue
        if best is None or ang>best[0]: best=(ang,t)
    return best
def one(i):
    try:
        info=fetch(BUCKET+i+'/mempro/info_rank_1.txt').decode()
        with tempfile.NamedTemporaryFile('w',suffix='.txt',delete=False) as f: f.write(info)
        d=insertion.read_info(f.name); os.unlink(f.name)
        c=re.search(r'Global curvature[^:\n]*: *(\S+)',info); n=t=a=None; core=''
        if d['potential_energy']>-15:
            o=fetch(BUCKET+i+'/mempro/oriented.pdb')
            with tempfile.NamedTemporaryFile('wb',suffix='.pdb',delete=False) as f: f.write(o)
            bb,half=insertion.read_beads(f.name); n=insertion.crossings(bb,half)
            ax=posecheck.helix_axes(*posecheck.read_beads(f.name)); t=round(posecheck.tilt(ax)) if len(ax)>=4 else None
            os.unlink(f.name); a=axis(o.decode())
            z=bb[:,2]; core='%d/%d/%d'%((abs(z)<10).sum(),(z>14).sum(),(z<-14).sum())
        return 'R|'+'|'.join(str(v) for v in (i[-4:],d['potential_energy'],d['membrane_thickness_A'],d['residues'],d['membrane_residues'],c.group(1) if c else '',n,t,'%.0f:%.0f'%a if a else '',core))
    except Exception as e: return 'X|%s|%s: %s'%(i[-4:],type(e).__name__,str(e)[:100])
with ThreadPoolExecutor(12) as ex:
    for l in ex.map(one,ids): print(l,flush=True)
