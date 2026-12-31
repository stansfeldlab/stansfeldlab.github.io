import sys,os,json,gzip,base64
sys.path.insert(0,os.path.abspath('.github/memprotmd'))
import snapshot as S, memplug as M
P=set(json.load(open('memprotmd/data/index.json'))['pending'])
for i in open('zz/ids.txt').read().strip().split(','):
    try:
        if i in P:
            meta=json.loads(S.get(S.BUCKET+i+'/'+S.BUILT+'/metadata.json')); t=S.get(S.BUCKET+i+'/'+S.BUILT+'/'+meta['viewer']['path'])
        else: t=S.get(S.BUCKET+i+'/'+M.SIM)
        t='\n'.join(l[:54] for l in t.decode('utf-8','replace').splitlines() if l[:6] in('ATOM  ','HETATM') and l[12:16].strip().lstrip('0123456789')[:1]!='H')
        s=base64.b64encode(gzip.compress(t.encode(),9)).decode()
        for k in range(0,len(s),20000): print('RR D|%s|%d|%s'%(i,k,s[k:k+20000]))
    except Exception as e: print('RR L|',i,e)
