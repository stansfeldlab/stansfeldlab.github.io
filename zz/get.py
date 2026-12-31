import urllib.request,gzip,json
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/'
def rd(u):
    try:
        b=urllib.request.urlopen(u,timeout=60).read(); return (gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b).decode('utf-8','replace')
    except Exception as e: return 'ERR %s'%e
for i in ('9w7x','9wxv','9o1m','9dwt','6s3k','21jt'):
    t=rd(B%i+'mempro/info_rank_1.txt')
    print('RR',i,'energy',[l for l in t.splitlines() if 'Potential Energy' in l or 'Curvature' in l or 'Membrane Thickness' in l][:6])
    print('RR',i,'pose',rd(B%i+'ccd2md/dppc/build/posecheck.json')[:420].replace('\n',' '))
