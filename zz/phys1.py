import sys,re,json,collections; sys.path.insert(0,'zz')
from broken import get,B,AA
import urllib.request
for p in sys.argv[1:]:
    p='pdb_0000'+p; r=B%p; host=r.split('/pdb/')[0]
    x=urllib.request.urlopen(host+'/?list-type=2&prefix=pdb/%s/ccd2md/'%p).read().decode()
    for k,d,s in re.findall(r'<Key>(.*?)</Key><LastModified>(.*?)</LastModified>.*?<Size>(\d+)',x): print('RR',k.split('/',2)[2],d,s)
    for m in('gram_negative_outer','dppc'):
        for f in('metadata.json','build/sidecheck.json','sidecheck.json','web.pdb'):
            t=get(r+'ccd2md/%s/%s'%(m,f))
            if not t: continue
            if f!='web.pdb': print('RR',m,f,t[:1500].replace('\n',' ')); continue
            z=collections.defaultdict(list); pz=[]
            for l in t.splitlines():
                if l[:4]!='ATOM' and l[:6]!='HETATM': continue
                a=l[12:16].strip(); n=l[17:21].strip()
                if l[17:20] in AA:
                    if a in('CA','BB'): pz.append(float(l[46:54]))
                else: z[n].append(float(l[46:54]))
            print('RR',m,'protein',len(pz),sorted(pz)[len(pz)//20],sorted(pz)[len(pz)//2],sorted(pz)[-len(pz)//20]); 
            for n,v in z.items(): v.sort(); print('RR',m,n,len(v),v[len(v)//20],v[len(v)//2],v[-len(v)//20])
