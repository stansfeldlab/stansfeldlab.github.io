import urllib.request,re
exec(open('zz/rebuilt.py').read().split("ids=open")[0].replace("subprocess.run([","(lambda *a,**k:0)([",1).replace("import gemmi","gemmi=None",1))
def code(u):
    try: r=urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=60); return str(r.status)
    except Exception as e: return str(getattr(e,'code',e))
for p in ('5lqz','6bqv','6k7y','7vhq','8wdu','9zez'):
    R=[];last=None
    for l in get(B%('pdb_0000'+p)+'memprotmd/dppc/structures/group_head.contacts.pdb').splitlines():
        if l[:4]=='ATOM' and (l[21],l[22:27])!=last: last=(l[21],l[22:27]); R.append(l[17:27])
    k=next((i for i,r in enumerate(R) if int(r[5:9])!=i+1),None)
    print('RR2',p,len(R),k,R[max(0,(k or 1)-2):(k or 1)+3])
for p in ('3jbr','11ll','8olt','1w5c','9k3q'):
    for f in ('','ccd2md/dppc/'):pass
    print('RR3',p,{f:code(B%('pdb_0000'+p)+f) for f in ('metadata.json','memprotmd/dppc/structures/web_vis.pdb','memprotmd/dppc/structures/at.pdb','memprotmd/dppc/structures/group_head.contacts.pdb','memprotmd/dppc/analysis/residues.csv')}, code('https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/%s_default_dppc/files/structures/web_vis.pdb'%p))
