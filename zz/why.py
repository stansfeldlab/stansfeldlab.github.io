import json,sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,'.github/memprotmd')
import memplug as M, snapshot as S, connected as C
data=json.load(open('memprotmd/data/index.json')); pend=set(data['pending'])
real=S.way_through
def one(p):
    got=[]
    def both(prot,lip,mid,cid,num,same,tm,ch):
        t=C.symmetry(prot,mid,cid,tm) if len(tm)>2 else None
        cr=max([M.crossings(np.array([dict(a)['CA'][2]-mid for i,(_,a) in enumerate(prot) if cid[i]==c and 'CA' in dict(a)])) for c in tm] or [0])
        o={'n':t[1] if t else 0,'cross':cr}
        if t and t[1]>2:
            for k,c in (('mid',True),('own','subunit')):
                w=real(prot,lip,mid,cid,num,same,tm,c)
                if w:
                    y=np.array(w['way']); X,E=C.atoms(prot,mid); q=y[:,:3]-(0,0,mid)
                    f=[v for v in C.facing(q,y[:,3],X,E) if abs(v[0])<=11]
                    o[k]=[w['min'],round(C.polar(q,y[:,3],X,E,20.) or 0,2),round(sum(v[2] for v in f)/max(1,sum(v[1] for v in f)),2),round(float(np.mean([v for z,v in zip(np.arange(len(w['wall']))*w['dz']+w['z0'],w['wall']) if abs(z)<11])),2) if w.get('wall') else None, round(float(np.median(np.hypot(*(y[:,:2]-np.array(t[0][:2])).T))),1)]
        got.append(o); return None
    S.way_through=both
    try:
        sim=p not in pend; meta={} if sim else json.loads(S.get(S.BUCKET+p+'/'+S.BUILT+'/metadata.json') or b'{}')
        text=S.get(S.BUCKET+p+'/'+(M.SIM if sim else S.BUILT+'/'+meta['viewer']['path']))
        M.make(text.decode('utf-8','replace'),None,False,True,True,False)
        return 'RR Y|%s|%s'%(p,json.dumps(got))
    except Exception as e: return 'RR Y|%s|%r'%(p,str(e)[:60])
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(one,open('zz/ids.txt').read().strip().split(',')): print(r,flush=True)
