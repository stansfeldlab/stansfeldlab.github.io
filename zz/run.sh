U=https://memprotmd-data.s3.eu-north-1.amazonaws.com/databases/PDB/thumbs
curl -s -o /dev/null -w "RR thumb %{http_code}\n" $U/pdb_00007vcf-ccd2md-molstar.jpg; curl -sf -o t.jpg $U/pdb_00007vcf-ccd2md-molstar.jpg && base64 -w 8000 t.jpg | nl -w1 -s'|' | sed 's/^/RR D|/'
python3 - <<'P'
import json,gzip,urllib.request,collections
g=lambda u:(lambda b:gzip.decompress(b) if b[:2]==b'\x1f\x8b' else b)(urllib.request.urlopen(u).read()).decode()
B='https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_00007vcf/ccd2md/dppc/'; m=json.loads(g(B+'metadata.json')); z=collections.defaultdict(list); p=[]
for l in g(B+m['viewer']['path']).splitlines():
    if l[:4]!='ATOM': continue
    if l[12:16].strip()=='CA' and l[17:20]!='DPP': z[l[21]].append(float(l[46:54]))
    if l[12:16].strip()=='P': p.append(float(l[46:54]))
print('RR chains',{k:round(sum(v)/len(v)) for k,v in z.items()}); h=collections.Counter(round(x/5)*5 for x in p); print('RR phosphates',sorted(h.items()))
P
