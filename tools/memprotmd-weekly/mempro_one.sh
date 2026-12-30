#!/usr/bin/env bash
# One new entry: ready.pdb from the deposited CIF (memprotmd-ready/from_cif.py, then ccd2md-test/prepare_ready.py),
# then MemPrO as CCD2MD runs it in a MemProtMD build (martinize2 with CCD2MD's elastic network, then
# mempro -f CG -res <PTM residues> with the Martini parameters CCD2MD points it at), then insertion.py's decision.
# A beta-barrel (BARREL=1) uses MemPrO's outer-membrane thickness, -mt 24. Any other protein whose pose in the flat
# membrane is not clearly good (curved.py), and that insertion.py does not rule out, is run once more with MemPrO -c,
# which bends the membrane only where that is much better.
# Writes OUT/ID/: ID.cif, ready.pdb, ready.json, prepared.pdb, info_rank_1.txt, oriented_rank_1.pdb.gz,
# sidedness.json, insertion.json, log.txt, and martinize/ (martinize2's output, gzipped: the build takes it with ccd2md
# -mzin rather than run martinize2 again, which can hang on a large complex); or error.txt with the stage that failed.
# Usage: mempro_one.sh ID BARREL OUT TOOLS
set -uo pipefail
ID=$1; BARREL=$2; OUT=$3/$1; TOOLS=$4
mkdir -p "$OUT"; W=$(mktemp -d); trap 'rm -rf "$W"' EXIT; cd "$W"
fail() { echo "$1" > "$OUT/error.txt"; tail -30 log.txt >> "$OUT/error.txt" 2>/dev/null; cp log.txt "$OUT/" 2>/dev/null; exit 0; }
: > log.txt
curl -fsSL --retry 5 --retry-all-errors -o "$ID.cif" "https://files.rcsb.org/download/${ID^^}.cif" || fail "download"
python -I "$TOOLS/memprotmd-ready/from_cif.py" "$ID.cif" ready.pdb ready.json --workdir rw >> log.txt 2>&1 || fail "ready.pdb"
python -I "$TOOLS/ccd2md-test/prepare_ready.py" ready.pdb prepared.pdb prepare.json "$ID" >> log.txt 2>&1 || fail "prepare"
# minutes by size: the 318 structures timed to 27 December 2026 took about 3 per 1,000 residues (rank correlation 0.93),
# martinize2 included, all within this; others ran on for hours. PATIENT=true, a second pass, allows three times as long
n=$(grep -c '^ATOM.\{9\}CA ' prepared.pdb); limit=$((8 + n * 12 / 1000)); [ "${PATIENT:-}" != true ] || limit=$((limit * 3))
[ -z "${HOLD_OVER:-}" ] || [ "$n" -le "$HOLD_OVER" ] || fail "held: $n residues, over $HOLD_OVER"
cp "$ID.cif" ready.pdb ready.json prepared.pdb "$OUT/"
code=0; timeout -k 60 "${limit}m" martinize2 -f prepared.pdb -o cg.top -x cg.pdb -ignh -elastic -ef 500 -eu 1.0 -el 0.5 -ea 0 -ep 0 -dssp \
  -p backbone >> log.txt 2>&1 || code=$?
case $code in 0) ;; 124|137) fail "martinize2: timeout ($limit minutes, $n residues)";; *) fail "martinize2";; esac
res=$(python -c "from ccd2md.FuncConv_hdf5 import ptm_residues; print(','.join(ptm_residues('cg.pdb')))" 2>>log.txt) || fail "ptm residues"
export PATH_TO_MARTINI=$(python -c "import ccd2md.FuncConv_hdf5 as f; print(f.newmartini)")
if [ "$BARREL" = 1 ]; then thick=(-mt 24); setting="beta-barrel: -mt 24"; else thick=(); setting="default thickness"; fi
code=0; timeout -k 60 "${limit}m" mempro -f cg.pdb -res "$res" -o mp "${thick[@]}" >> log.txt 2>&1 || code=$?
case $code in 0) ;; 124|137) fail "mempro: timeout ($limit minutes, $n residues)";; *) fail "mempro";; esac
[ -s mp/Rank_1/info_rank_1.txt ] || fail "mempro: no info_rank_1.txt"
flat=()
if [ "$BARREL" != 1 ]; then
  python -I "$TOOLS/memprotmd-weekly/insertion.py" mp/Rank_1/info_rank_1.txt mp/Rank_1/oriented_rank_1.pdb flat.json >> log.txt 2>&1 || fail "insertion"
  bend=$(python -I "$TOOLS/memprotmd-weekly/curved.py" mp/Rank_1/oriented_rank_1.pdb mp/Rank_1/info_rank_1.txt 2>> log.txt) \
    || { bend=no; echo "curved.py failed: the flat pose is kept" >> log.txt; echo "::warning::$ID: curved.py failed, so the flat pose is kept"; }
  if [[ "$bend" = yes* ]] && ! grep -q '"call": "stop"' flat.json; then
    echo "MemPrO -c: $bend" >> log.txt
    # a run that fails or takes too long leaves the flat pose, which passed or is held on its own
    if timeout -k 60 "${limit}m" mempro -f cg.pdb -res "$res" -o mpc -c >> log.txt 2>&1 && [ -s mpc/Rank_1/info_rank_1.txt ]; then
      mv mp mp-flat; mv mpc mp; flat=(--flat flat.json); setting="$setting, -c"
    else
      echo "MemPrO -c did not finish: the flat pose is kept" >> log.txt
    fi
  fi
fi
# which way up: UniProt's topology, else MemPrO's own call (sidedness.py); the pose kept is the one the build uses
python -I "$TOOLS/memprotmd-weekly/sidedness.py" "$ID.cif" mp/Rank_1/oriented_rank_1.pdb mp/Rank_1/info_rank_1.txt \
  "$OUT/sidedness.json" --apply oriented.pdb --info-out info.txt >> log.txt 2>&1 || fail "sidedness"
cp info.txt "$OUT/info_rank_1.txt"; gzip -c oriented.pdb > "$OUT/oriented_rank_1.pdb.gz"
python -I "$TOOLS/memprotmd-weekly/insertion.py" mp/Rank_1/info_rank_1.txt mp/Rank_1/oriented_rank_1.pdb \
  "$OUT/insertion.json" --setting "$setting" "${flat[@]}" >> log.txt 2>&1 || fail "insertion"
mkdir -p "$OUT/martinize"; cp cg.pdb cg.top molecule_*.itp "$OUT/martinize/" && gzip -f "$OUT"/martinize/*
cp log.txt "$OUT/"
