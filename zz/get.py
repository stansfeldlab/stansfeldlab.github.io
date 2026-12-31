import json,urllib.request,io,base64
from PIL import Image
L=json.load(open('zz/list.json')); U='https://memprotmd-data.s3.eu-north-1.amazonaws.com/databases/PDB/thumbs/%s-molstar.jpg'
def out(n,im,q):
    b=io.BytesIO(); im.save(b,'JPEG',quality=q); t=base64.b64encode(b.getvalue()).decode()
    for k in range(0,len(t),20000): print(f'D|{n}|{k//20000}|{t[k:k+20000]}')
for n,px,q in [(x[0],360,82) for x in L['small']]+[(x,1000,88) for x in L['big']]:
    try: im=Image.open(io.BytesIO(urllib.request.urlopen(U%n,timeout=60).read())).convert('RGB')
    except Exception as e: print('RR missing',n,e); continue
    if px<1000: im=im.resize((px,px),Image.LANCZOS)
    f=dict(map(tuple,L['small'])).get(n) if px<1000 else 0
    if f: im=im.rotate(180)
    out(n if px<1000 else 'B-'+n,im,q)
