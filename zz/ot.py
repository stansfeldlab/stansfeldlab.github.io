import subprocess,os,glob
subprocess.run(['gh','run','download','51981136328','-R',os.environ['GITHUB_REPOSITORY'],'-n','systems','-D','s'])
for f in glob.glob('s/plan/*-assemble.err'):
    t=open(f).read().strip()
    if t: print('RR',f[-17:],t[-400:].replace('\n',' '))
import urllib.request,gzip
b=urllib.request.urlopen('https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_00009qp4/memprotmd/dppc/structures/web_vis.pdb').read(); t=(gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode()
L=[l for l in t.split('\n') if l[:4]=='ATOM']; print('RR 9qp4 atoms',len(L),'residues',len({l[21:27] for l in L}),'|',L[-1],'|',t[-200:].replace('\n','/'))
