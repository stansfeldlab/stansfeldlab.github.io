import json,io,urllib.request,base64,textwrap,time
from concurrent.futures import ThreadPoolExecutor
from PIL import Image,ImageDraw,ImageFont
J=json.load(open('zz/pairs.json')); B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/databases/PDB/thumbs/%s-molstar.jpg'
import glob
F=glob.glob('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf')+glob.glob('/usr/share/fonts/**/*Sans-Regular.ttf',recursive=True); FB=glob.glob('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf')+glob.glob('/usr/share/fonts/**/*Sans-Bold.ttf',recursive=True)
f=ImageFont.truetype(F[0],15); fb=ImageFont.truetype(FB[0],22); fh=ImageFont.truetype(FB[0],24)
P=230
def get(a):
    n,fl=a
    for t in range(3):
        try: i=Image.open(io.BytesIO(urllib.request.urlopen(B%n,timeout=60).read())).convert('RGB'); break
        except Exception: i=None; time.sleep(1)
    if i is None: return None
    i=i.resize((P,P),Image.LANCZOS); return i.transpose(FLIPOP) if fl else i
FLIPOP=Image.ROTATE_180
with ThreadPoolExecutor(16) as p:
    A=list(p.map(get,[(j['file'],j['flip']) for j in J])); R=list(p.map(get,[(j['rfile'],j['rflip']) for j in J]))
print('RR missing',[j['id'][8:] for j,a in zip(J,A) if a is None],[j['ref'][8:] for j,a in zip(J,R) if a is None])
n=0
for sec,head in (('two','Looks upside down: at least two relatives agree'),('one','Less certain: one relative, or relatives that disagree')):
    L=[(j,a,r) for j,a,r in zip(J,A,R) if j['sec']==sec]; per=18
    for s in range(0,len(L),per):
        n+=1; q=L[s:s+per]; W=2*P+16; H=P+78; rw=(len(q)+2)//3
        im=Image.new('RGB',(3*W+16,60+rw*H),'white'); d=ImageDraw.Draw(im)
        d.text((14,14),f"{head} ({s+1}\u2013{s+len(q)} of {len(L)})",font=fh,fill='#1c2330')
        for c,(j,a,r) in enumerate(q):
            x=14+(c%3)*W; y=60+(c//3)*H
            for k,(i,bg) in enumerate(((a,'#c8003f'),(r,'#2f7d4f'))):
                X=x+k*(P+1)
                if i: im.paste(i,(X,y))
                else: d.text((X+50,y+100),'no picture',font=f,fill='#888')
                d.rectangle((X,y,X+P-1,y+P-1),outline=bg,width=2)
            d.text((x+2,y+P+4),j['id'][8:].upper(),font=fb,fill='#c8003f'); d.text((x+P+3,y+P+4),j['ref'][8:].upper()+' (settled)',font=fb,fill='#2f7d4f')
            t=j['title']; 
            while d.textlength(t,font=f)>2*P-6: t=t[:-2]
            d.text((x+2,y+P+34),t+('' if t==j['title'] else '\u2026'),font=f,fill='#444')
        b=io.BytesIO(); im.save(b,'JPEG',quality=80); s6=base64.b64encode(b.getvalue()).decode()
        print()
        for i in range(0,len(s6),8000): print('D|%02d|%d|%s'%(n,i//8000,s6[i:i+8000]))
print('RR sheets',n)
