i=9vks; b=https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000$i/ccd2md/dppc
for f in parameters/em.mdp parameters/10ns-pr-membrane.mdp build/command.txt topology/topol.top topology/topol_final.top topology/system.top; do curl -sf --compressed $b/$f > f.txt && { echo "RR == $f"; head -60 f.txt | sed 's/^/RR /'; }; done
curl -sf --compressed $b/structure.pdb > s.pdb; ls -la s.pdb | sed 's/^/RR /'; head -4 s.pdb | sed 's/^/RR /'; grep -E "^(ATOM|HETATM)" s.pdb | cut -c18-21 | sort | uniq -c | sort -rn | head -40 | sed 's/^/RR /'; grep DPPC s.pdb | head -135 | sed 's/^/RR /'
