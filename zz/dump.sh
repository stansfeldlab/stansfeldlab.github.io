for i in 7ahl 2oau 1jb0; do curl -sf --compressed "https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000$i/memprotmd/dppc/structures/web_vis.pdb" > w.pdb; file w.pdb | sed 's/^/RR f /'; gunzip -c < w.pdb > w2.pdb 2>/dev/null || cp w.pdb w2.pdb
grep -E "^(ATOM|HETATM)" w2.pdb | cut -c1-54 | grep -vE " (H|[0-9]H)" | gzip -9 | base64 -w 20000 | nl -w1 -s'|' | sed "s/^/RR D|$i|/"; done
