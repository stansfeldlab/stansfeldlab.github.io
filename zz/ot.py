import urllib.request,base64,io
from PIL import Image,ImageDraw
L='6bms 6eig 6jbj 7pow 7tx6 7tx7 8j58 8rga 9p0m 9qp4 9tby'.split(); P=420; s=Image.new('RGB',(P*min(4,len(L)),P*((len(L)+3)//4)),'white')
for k,i in enumerate(L):
    im=Image.open(io.BytesIO(urllib.request.urlopen('https://memprotmd-data.s3.eu-north-1.amazonaws.com/databases/PDB/thumbs/pdb_0000%s-molstar.jpg'%i).read())).convert('RGB').resize((P,P)); ImageDraw.Draw(im).text((8,8),i.upper(),fill='red'); s.paste(im,(P*(k%4),P*(k//4)))
b=io.BytesIO(); s.save(b,'JPEG',quality=85); x=base64.b64encode(b.getvalue()).decode(); print()
for i in range(0,len(x),8000): print('D|p|%d|%s'%(i//8000,x[i:i+8000]))
