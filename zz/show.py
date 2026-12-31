import json,glob,os
for f in sorted(glob.glob('memprotmd/data/lumens/pdb_*.json')):
    print('RR J|%s|%s'%(os.path.basename(f)[4:-5].lstrip('0') or 0, json.dumps(json.load(open(f)),separators=(',',':'))))
