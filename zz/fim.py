import sys,os,glob,subprocess,base64,io,re; sys.path.insert(0,'zz')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import kincheck as K; from vecrd import rdp
from kinall import g
import urllib.request,difflib
UP={'P30130':'FimD','P31697':'FimC','P04128':'FimA','P08189':'FimF','P08190':'FimG','P08191':'FimH'}
seq={}
for a in UP: 
    t=urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/%s.fasta'%a,timeout=60).read().decode(); seq[a]=''.join(t.split('\n')[1:])
feat=urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/P30130.txt',timeout=60).read().decode(); print('RR0',[l for l in feat.splitlines() if l[:21].strip().startswith('FT   SIGNAL') or 'TOPO' in l or 'SUBCELL' in l][:6])
C={'FimD plug/barrel':'#5b7fb5','FimD N-term domain':'#1b2a6b','FimD C-term domains':'#7a4bb0','FimC (chaperone)':'#2a9d4a','FimA':'#e07b00','FimF':'#00a0a0','FimG':'#c02080','FimH':'#8a5a00','?':'#999999'}
fig,ax=plt.subplots(2,2,figsize=(10,11)); used=set()
for q,(i,run) in zip(ax.flat,(('9fw9',None),('9fwb','52180719663'),('9fwz','52180719663'),('9fy9','52180719663'))):
    if run:
        subprocess.run(['gh','run','download',run,'-R',os.environ['GITHUB_REPOSITORY'],'-n','build-%s-gram_negative_outer'%i,'-D','n/'+i],capture_output=True); p=glob.glob('n/%s/**/%s.pdb'%(i,i),recursive=True)[0]
    else: g(i); p='w/%s.pdb'%i
    s,x,k,h=rdp(p); m=(k.mean(0)+h.mean(0))/2; u=np.linalg.svd(k-k.mean(0),full_matrices=False)[2][2]; u*=np.sign((k.mean(0)-h.mean(0))@u); X=x-m
    lab=[('?',0)]*len(s); cut=[0]+[j+1 for j in range(len(x)-1) if np.linalg.norm(x[j+1]-x[j])>6]+[len(x)]
    for a0,b0 in zip(cut,cut[1:]):
        best=max(((sum(b.size for b in difflib.SequenceMatcher(None,seq[a],s[a0:b0],autojunk=False).get_matching_blocks() if b.size>=6),a) for a in UP))
        if best[0]<6: continue
        for b in difflib.SequenceMatcher(None,seq[best[1]],s[a0:b0],autojunk=False).get_matching_blocks():
            for t in range(b.size): lab[a0+b.b+t]=(best[1],b.a+t+1)
        L=None
        for t in range(a0,b0):
            if lab[t][0]=='?' and L: lab[t]=L
            L=lab[t] if lab[t][0]!='?' else L
    def nm(a,r):
        if a=='?': return '?'
        if a!='P30130': return UP[a]+(' (chaperone)' if UP[a]=='FimC' else '')
        r-=45; return 'FimD N-term domain' if r<=125 else 'FimD C-term domains' if r>=665 else 'FimD plug/barrel'
    N=[nm(*l) for l in lab]; v=np.cross(u,[1,0,0] if i!='9fy9' else [0,1,0]); v/=np.linalg.norm(v)
    q.scatter((k-m)@v,(k-m)@u,s=5,c='#d1495b'); q.scatter((h-m)@v,(h-m)@u,s=5,c='#e0a526')
    for a0,b0 in zip(cut,cut[1:]):
        for t in range(a0,b0-1): q.plot(X[t:t+2]@v,X[t:t+2]@u,lw=1.3,c=C[N[t]])
    z=X@u
    for n in dict.fromkeys(N): w=z[[j for j,y in enumerate(N) if y==n]]; used.add(n); print('RR',i,n,'n=%d'%len(w),'z %.0f to %.0f, median %.0f'%(w.min(),w.max(),np.median(w)))
    print('RR pieces',i,[(N[a0],b0-a0,round(float(np.median(z[a0:b0])))) for a0,b0 in zip(cut,cut[1:]) if b0-a0>15])
    q.set_aspect('equal'); q.axis('off'); q.set_title(i.upper()+(' rebuilt' if run else ' published'),fontsize=13)
fig.legend([plt.Line2D([],[],c=C[n],lw=4) for n in C if n in used]+[plt.Line2D([],[],marker='o',ls='',c='#d1495b'),plt.Line2D([],[],marker='o',ls='',c='#e0a526')],[n for n in C if n in used]+['LPS (outside)','Phospholipid (periplasm)'],loc='lower center',ncol=3,fontsize=11,frameon=False)
fig.tight_layout(rect=(0,.09,1,1)); o=io.BytesIO(); fig.savefig(o,format='jpg',dpi=100,pil_kwargs={'quality':75}); s=base64.b64encode(o.getvalue()).decode(); print()
for j in range(0,len(s),8000): print('D|%d|%s'%(j//8000,s[j:j+8000]))
