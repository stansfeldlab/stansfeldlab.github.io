mkdir -p a; gh run download 52897908153 -R stansfeldlab/stansfeldlab.github.io -D a -n build-38ki-dppc
find a -name "38ki_proteinCG.pdb" -o -name "oriented_rank_*" -o -name "orientations*" -o -name "info*" | sed 's/^/RR f /'
sed 's/^/RR i /' a/38ki_MemPrO/Rank_1/info_rank_1.txt
f=$(find a -name "38ki_proteinCG.pdb" | head -1); [ -z "$f" ] && f=a/38ki_MemPrO/Rank_1/oriented_rank_1.pdb
grep "^ATOM" "$f" | grep -v DUM | gzip -9 | base64 -w 20000 | nl -w1 -s'|' | sed 's/^/RR D|/'
