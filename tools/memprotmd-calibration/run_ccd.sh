#!/usr/bin/env bash
# As run_one.sh, but MemPrO with the search a CCD2MD build uses (-ng 5 -ni 15: 5 starting orientations, 15
# minimisation iterations; MemPrO's own defaults are 36 and 150), at MemPrO's default thickness and at -mt 24.
# Writes OUT/<id>-ccd.txt/.pdb.gz and OUT/<id>-ccd24.txt/.pdb.gz, or OUT/<id>.err.
set -uo pipefail
ID=$1; OUT=$2; TOOLS=$3
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT; cd "$W"
fail() { echo "$1" > "$OUT/$ID.err"; tail -20 log.txt >> "$OUT/$ID.err" 2>/dev/null; exit 0; }
curl -fsSL --retry 5 --retry-all-errors -o "$ID.cif" "https://files.rcsb.org/download/${ID^^}.cif" || fail "download"
python -I "$TOOLS/memprotmd-ready/from_cif.py" "$ID.cif" ready.pdb ready.json --workdir rw > log.txt 2>&1 || fail "ready.pdb"
python -I "$TOOLS/ccd2md-test/prepare_ready.py" ready.pdb prepared.pdb prepare.json "$ID" >> log.txt 2>&1 || fail "prepare"
martinize2 -f prepared.pdb -o cg.top -x cg.pdb -ignh -elastic -ef 500 -eu 1.0 -el 0.5 -ea 0 -ep 0 -dssp \
  -p backbone >> log.txt 2>&1 || fail "martinize2"
res=$(python -c "from ccd2md.FuncConv_hdf5 import ptm_residues; print(','.join(ptm_residues('cg.pdb')))" 2>>log.txt) || fail "ptm"
export PATH_TO_MARTINI=$(python -c "import ccd2md.FuncConv_hdf5 as f; print(f.newmartini)")
for v in ccd ccd24; do
  extra=(); [ $v = ccd24 ] && extra=(-mt 24)
  if mempro -f cg.pdb -res "$res" -o "$v" -ng 5 -ni 15 "${extra[@]}" >> log.txt 2>&1; then
    cp "$v/Rank_1/info_rank_1.txt" "$OUT/$ID-$v.txt"; gzip -c "$v/Rank_1/oriented_rank_1.pdb" > "$OUT/$ID-$v.pdb.gz"
  fi
done
[ -f "$OUT/$ID-ccd.txt" ] || fail "mempro"
