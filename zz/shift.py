import sys,json,collections
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,'.github/memprotmd'); import snapshot as S
W=json.load(open('zz/w.json'))
def dum(t,pr):
    D=np.array([(float(l[30:38]),float(l[38:46]),float(l[46:54])) for l in t.splitlines() if l[:4] in('ATOM','HETA') and l[17:20]=='DUM']); return D
def one(a):
    p,w=a
    try:
        b=S.BUCKET+p+'/'; prot,lip=S.read_system(S.get(b+S.BUILT+'/web.pdb').decode()); mid,th,up=S.bilayer(lip)
        P=np.array([x[2] for i,_,n,x in lip if n=='P']); ca=np.array([dict(a).get('CA',(np.nan,)*3) for _,a in prot]); c0=np.nanmean(ca,0)
        o=dict(p=p,w=w,th=round(th,1),mid=round(mid,1),psd=round(float(np.std(P[P>mid])),1))
        for ds in('mempro','memprod'):
            t=S.get(b+ds+'/web.pdb').decode(); D=dum(t,0); q,_=S.read_system(t); c=np.array([dict(a).get('CA',(np.nan,)*3) for _,a in q]) if q else None
            z=D[:,2]; o[ds]=round(float((np.percentile(z,97)+np.percentile(z,3))/2-mid),1); o[ds+'_n']=len(D)
            if c is not None and len(c)==len(ca): o[ds+'_rms']=round(float(np.sqrt(np.nanmean(((c-ca)**2).sum(1)))),1)
        m=json.loads(S.get(b+S.BUILT+'/metadata.json')); o['date']=(m.get('validation_record')or{}).get('date'); o['cmd']=(m['build'].get('ccd2md')or{}).get('command','')[-60:]
        r=S.get(b+S.BUILT+'/build/result.json'); r=json.loads(r) if r else {}; o['side']=str(r.get('sidedness'))[:60]
        return o
    except Exception as e: return dict(p=p,w=w,err=str(e)[:80])
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(one,W.items()))
    for w in('CCD2MD looks wrong','simulation looks wrong','unclear','agree'):
        g=[r for r in R if r['w']==w and 'mempro' in r]; 
        for k in('mempro','memprod'): v=np.abs([r[k] for r in g]); print('RR',w,len(g),k,'plane vs lipid centre |A|: median %.1f'%np.median(v),'>3:',int((v>3).sum()),'>6:',int((v>6).sum()))
    for r in R:
        if r['w'].startswith('CCD'): print('RR',json.dumps(r))
