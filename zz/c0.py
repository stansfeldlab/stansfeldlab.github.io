import re,json
exec(open('zz/sus.py').read().split("if __name__")[0])
for p in('pdb_00007in1','pdb_00001bl8','pdb_00009sej'):
    x=get('https://memprotmd-data.s3.eu-north-1.amazonaws.com/?list-type=2&max-keys=300&prefix=pdb/'+p+'/')
    print('RR',p,[k.split('/',2)[2]+':'+s for k,s in re.findall(r'<Key>([^<]+)</Key>.*?<Size>(\d+)<',x,re.S) if 'memprotmd/' not in k and not k.endswith('.itp')])
    t=get(B%p+'ccd2md/dppc/web.pdb').splitlines(); print('RR w',len(t),t[0],t[1:5],[l for l in t if 'DPPC' in l[:22] or ' DPP' in l[:22]][:2])
    ca=read('\n'.join(t)); print('RR r',len(ca[0]),int((ca[2]>1.9).sum()),ca[2].max(),len(ca[3]),ca[4])
