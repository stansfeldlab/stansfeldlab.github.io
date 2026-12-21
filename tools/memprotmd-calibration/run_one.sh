#!/usr/bin/env bash
# MemPrO on one entry, as CCD2MD runs it in a MemProtMD build: ready.pdb from the deposited CIF (from_cif.py),
# prepare_ready.py, martinize2 with CCD2MD's default elastic network, then mempro -f CG -res <PTMs> -o DIR with the
# Martini parameters CCD2MD points it at. Writes OUT/<id>.txt (MemPrO's info_rank_1.txt) or OUT/<id>.err.
set -uo pipefail
ID=$1; OUT=$2; TOOLS=$3
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT; cd "$W"
fail() { echo "$1" > "$OUT/$ID.err"; tail -20 log.txt >> "$OUT/$ID.err" 2>/dev/null; exit 0; }
curl -fsSL --retry 5 --retry-all-errors -o "$ID.cif" "https://files.rcsb.org/download/${ID^^}.cif" || fail "download"
start=$(date +%s)
python -I "$TOOLS/memprotmd-ready/from_cif.py" "$ID.cif" ready.pdb ready.json --workdir rw > log.txt 2>&1 || fail "ready.pdb"
python -I "$TOOLS/ccd2md-test/prepare_ready.py" ready.pdb prepared.pdb prepare.json "$ID" >> log.txt 2>&1 || fail "prepare"
martinize2 -f prepared.pdb -o cg.top -x cg.pdb -ignh -elastic -ef 500 -eu 1.0 -el 0.5 -ea 0 -ep 0 -dssp \
  -p backbone >> log.txt 2>&1 || fail "martinize2"
res=$(python -c "from ccd2md.FuncConv_hdf5 import ptm_residues; print(','.join(ptm_residues('cg.pdb')))" 2>>log.txt) || fail "ptm"
export PATH_TO_MARTINI=$(python -c "import ccd2md.FuncConv_hdf5 as f; print(f.newmartini)")
mempro -f cg.pdb -res "$res" -o mp >> log.txt 2>&1 || fail "mempro"
cp mp/Rank_1/info_rank_1.txt "$OUT/$ID.txt" || fail "no info_rank_1"
gzip -c mp/Rank_1/oriented_rank_1.pdb > "$OUT/$ID.pdb.gz"
# The outer-membrane setting: a thinner starting membrane (MemPrO -mt 24, its default for an outer membrane)
if mempro -f cg.pdb -res "$res" -o mp24 -mt 24 >> log.txt 2>&1; then
  cp mp24/Rank_1/info_rank_1.txt "$OUT/$ID-mt24.txt"; gzip -c mp24/Rank_1/oriented_rank_1.pdb > "$OUT/$ID-mt24.pdb.gz"
fi
python -c "import json; r=json.load(open('ready.json')); r['seconds']=$(( $(date +%s) - start )); r['ptm_res']='$res'; json.dump(r, open('$OUT/$ID.json','w'))"
