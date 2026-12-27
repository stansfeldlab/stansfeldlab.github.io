import sys,re,json,collections; sys.path.insert(0,'zz')
import numpy as np
from broken import get,B,AA
from concurrent.futures import ProcessPoolExecutor
O=json.load(open('zz/ori.json'))
def one(p):
    q='pdb_0000'+p
    try:
        t=get(B%q+'ccd2md/physiological/web.pdb')
        if not t: return p,'NONE'
        P=[];K=[];H=[]
        for l in t.splitlines():
            if l[:4]!='ATOM' and l[:6]!='HETATM': continue
            a=l[12:16].strip(); n=l[17:21].strip(); z=float(l[46:54])
            if l[17:20] in AA:
                if a in('CA','BB'): P.append(z)
            elif n.startswith('KLA') or n in('LPS','REMP'): K.append(z)
            elif a.startswith('PO') or a=='P': H.append(z)
        P=np.array(P); o=(O['flip'].get(q),O['side'].get(q))
        if not K: return p,'NOKLA lip=%d'%len(H)
        K=np.array(K); H=np.array(H); up=np.median(K)>np.median(H); c=(np.median(K)+np.median(H))/2
        j=get(B%q+'ccd2md/physiological/build/sidecheck.json') or '-'; r=get(B%q+'ccd2md/physiological/metadata.json') or '{}'
        m=re.search(r'"(?:sidecheck|orientation|side)"\s*:\s*(\{[^}]*\}|"[^"]*")',r)
        return p,'lps=%s flip=%s side=%s n=%d above=%d below=%d core=%d klaz=%.0f phz=%.0f sc=%s md=%s'%('up' if up else 'down',*o,len(P),(P>c+20).sum(),(P<c-20).sum(),(abs(P-c)<16).sum(),np.median(K),np.median(H),j[:120].replace('\n',''),m and m[1][:160].replace('\n',''))
    except Exception as x: return p,'ERR '+repr(x)[:80]
if __name__=='__main__':
    ids=open('zz/gno.txt').read().split()
    with ProcessPoolExecutor(8) as ex:
        for p,s in ex.map(one,ids,chunksize=4): print('RR',p,s,flush=True)
    for f in('command.txt','result.json'): print('RR1',f,(get(B%'pdb_00009p1u'+'ccd2md/physiological/build/'+f) or '')[:1600].replace('\n',' '))
    print('RR1 meta',(get(B%'pdb_00009p1u'+'ccd2md/physiological/metadata.json') or '')[:1500].replace('\n',' '))
