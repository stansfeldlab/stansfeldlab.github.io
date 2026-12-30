"""Beta-strand and helical spans per chain in every weekly screen (read only)."""
import glob,json,sys
seen=set()
for f in glob.glob('scr/**/chain_evidence.jsonl',recursive=True):
    for line in open(f):
        r=json.loads(line); i=r['pdb'].lower()
        if i in seen or r['call'] not in ('integral candidate','needs review'): continue
        H=B=0; best=(0,0); n=0
        for c in r['chains'].values():
            h=b=0
            for e in c['evidence']:
                if e['kind']=='Intramembrane' or e['observed']!=e['length'] or not e['observed']: continue
                if e.get('structural_check',{}).get('status','geometry supported')!='geometry supported': continue
                if e['kind']=='beta strand' or e.get('description','').startswith('Beta'): b+=1
                elif e['kind'] in ('helix','Transmembrane'): h+=1
            H+=h; B+=b; best=max(best,(b,h)); n+=1
        seen.add(i)
        if B: print('Z|%s|%d|%d|%d|%d|%d|%s'%(i,H,B,best[0],best[1],n,r['title'][:90].replace('|','/')))
print('ZN',len(seen))
