#!/usr/bin/env bash
# Assembles every entry of a MemProtMD systems run into out/pdb/pdb_0000<id>/ (tools/memprotmd-systems/assemble.py)
# from its build artifacts in builds/build-<id>-<membrane> and its plan in plan/. Used by memprotmd-systems.yml after
# its builds, and by memprotmd-systems-assemble.yml for an earlier run. Environment: BUILDS (the plan's JSON list of
# {id, storage, membrane, ...}), RUN (the URL of the run that made the builds), GITHUB_STEP_SUMMARY.
# Exits 1 if any planned entry was not assembled; the entries that were stay in out/.
set -uo pipefail
mkdir -p out
{ echo '### Assembled entries'; echo; echo '| ID | mempro | memprod | ccd2md/dppc | ccd2md/physiological | Notes |'; echo '|---|---|---|---|---|---|'; } >> "$GITHUB_STEP_SUMMARY"
for row in $(echo "$BUILDS" | jq -c '[.[] | {id, storage}] | unique | .[]'); do
  id=$(jq -r .id <<< "$row"); storage=$(jq -r .storage <<< "$row")
  ID=$(tr '[:lower:]' '[:upper:]' <<< "$id")
  dppc="builds/build-$id-dppc"; given=(--dppc "$dppc")
  preset=$(jq -r 'select(.status=="assigned") | .preset' "plan/$id-assignment.json")
  if [ -e "plan/$id-physiological-only" ]; then      # added to a published entry, from the pose published with it
    dppc="builds/build-$id-$preset"; given=(--saved "$dppc/saved")
    [ -d "$dppc/saved/Rank_1" ] || { echo "| $ID | published | published | published | build missing or failed | |" >> "$GITHUB_STEP_SUMMARY"; continue; }
  fi
  [ -d "$dppc/${id}_MemPrO" ] || { echo "| $ID | | | DPPC build missing or failed | | |" >> "$GITHUB_STEP_SUMMARY"; continue; }
  for f in versions.txt ccd2md-pkg/mdp_files/em.mdp result.json; do
    [ -s "$dppc/$f" ] || { echo "| $ID | | | DPPC build has no $f | | |" >> "$GITHUB_STEP_SUMMARY"; continue 2; }
  done
  ref=()
  if [ -n "$storage" ]; then
    curl -fsSL --retry 6 --retry-all-errors --retry-delay 15 -o "plan/$id-web_vis.pdb" \
      "https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/${storage}_default_dppc/files/structures/web_vis.pdb" \
      || { echo "| $ID | | | | | snapshot unavailable |" >> "$GITHUB_STEP_SUMMARY"; continue; }
    why=$(python3 -I "$(dirname "$0")/snapcheck.py" "plan/$id-web_vis.pdb" "$dppc/$id-prepared.pdb"); code=$?
    case $code in
      0) ref=(--reference "plan/$id-web_vis.pdb");;
      3) echo "::warning::$ID: $why; the systems are kept in MemPrO's frame";;
      *) echo "| $ID | | | | | snapshot not checked |" >> "$GITHUB_STEP_SUMMARY"; continue;;
    esac
  fi       # a new entry (no Oxford storage), or one whose snapshot breaks off (snapcheck.py), is referenced to its prepared protein in MemPrO's frame
  sw=(); while read -r name version; do sw+=(--software "$(tr '[:upper:]' '[:lower:]' <<< "$name")=$version"); done \
    < <(grep -iE '^(ccd2md|mempro|memprod|cg2at-lite|vermouth) ' "$dppc/versions.txt")
  sw+=(--software "gromacs=$(grep -m1 -o '[0-9][0-9.]*' <(grep 'GROMACS version' "$dppc/versions.txt"))")
  extra=()
  if [ -n "$preset" ]; then
    extra=(--physiological "builds/build-$id-$preset" --assignment "plan/$id-assignment.json")
    [ -d "builds/build-$id-$preset" ] || extra=()
  fi
  if python3 -I "$(dirname "$0")/assemble.py" "$id" out --cif "$dppc/$id-deposited.cif" \
      ${ref[@]+"${ref[@]}"} "${given[@]}" ${extra[@]+"${extra[@]}"} "${sw[@]}" \
      --ccd2md-dir "$dppc/ccd2md-pkg" --run "$RUN" > "plan/$id-assemble.json" 2> "plan/$id-assemble.err"; then
    jq -r --arg id "$ID" '"| \($id) | \(.datasets.mempro) | \(.datasets.memprod) | \(.datasets["ccd2md/dppc"]) | \(.datasets["ccd2md/physiological"]) | CA RMSD to \(.reference) \((.ccd2md_dppc // .ccd2md_physiological).ca_rmsd_to_snapshot) Å |"' \
      "plan/$id-assemble.json" >> "$GITHUB_STEP_SUMMARY"
  else
    rm -rf "out/pdb/pdb_0000$id"      # a refused entry leaves nothing to publish
    echo "| $ID | | | | | assembly failed: $(tail -c 200 "plan/$id-assemble.err" | tr '\n|' '  ') |" >> "$GITHUB_STEP_SUMMARY"
  fi
done
planned=$(echo "$BUILDS" | jq -r '[.[].id] | unique | length')
made=$(ls out/pdb 2>/dev/null | wc -l | tr -d ' ')
echo "assembled $made of $planned entries"
[ "$made" -eq "$planned" ] || { echo "::error::assembled $made of $planned entries"; exit 1; }
