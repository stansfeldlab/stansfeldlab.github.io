for i in 5era 9vks; do b=https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000$i
curl -s --compressed $b/ccd2md/dppc/metadata.json | gunzip -c 2>/dev/null > m.json || curl -s --compressed $b/ccd2md/dppc/metadata.json > m.json
[ -s m.json ] || curl -s --compressed $b/ccd2md/dppc/metadata.json > m.json
python3 -c "
import json;d=json.load(open('m.json'));print(json.dumps(d,indent=0))" | sed "s/^/RR $i /"; done
