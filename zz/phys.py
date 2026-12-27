import json,collections
R=[json.loads(l) for l in open('art/physiological-assignments.jsonl') if l.strip()]
print('RR n',len(R)); print('RR assigned',dict(collections.Counter(r['preset'] for r in R if r['preset'])))
print('RR draft',dict(collections.Counter(r.get('draft_preset') for r in R if r.get('draft_preset'))))
for k,v in collections.Counter(r['reason'] for r in R if not r['preset'] and not r.get('draft_preset')).most_common(30): print('RR why',v,k)
sp=collections.Counter()
for r in R:
    if r.get('draft_preset')=='gram_positive_plasma': sp.update({(e.get('organism') or '?').split(' (')[0] for e in r['evidence'] if e.get('preset')})
print('RR gp',sp.most_common(15))
om=collections.Counter(); fu=collections.Counter()
for r in R:
    for e in r['evidence']:
        l=[x.lower() for x in e.get('locations') or []]
        if any('mitochondrion outer' in x for x in l): om[(e.get('lineage') and ('Metazoa' in e['lineage'] and 'animal' or 'other'))]+=1; break
print('RR omm',dict(om))
