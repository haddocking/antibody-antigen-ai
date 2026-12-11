#!/bin/bash
# Run proABC-2 on every antibody model to predict the paratope.
# Executed ON tintin via sbatch (not the login node). Expects, per complex SID,
# ~/abai/work/<SID>/<SID>_ab_imgt.pdb (heavy chain H, light chain L).
#SBATCH -J proabc2
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 03:00:00
#SBATCH -o /trinity/login/abonvin/abai/proabc2.log
set -u
ROOT=~/abai
export HMMER_PATH="$ROOT/hmmer/bin"
export IGBLAST_PATH="$ROOT/ncbi-igblast-1.14.0/bin"
export IGDATA="$ROOT/ncbi-igblast-1.14.0"
# igblast 1.14.0 needs libnsl.so.1 (absent on Rocky 9 nodes); provided via conda
export LD_LIBRARY_PATH="$ROOT/syslibs/lib:${LD_LIBRARY_PATH:-}"
source "$ROOT/.venv/bin/activate"

ok=0; fail=0
for d in "$ROOT"/work/*/; do
  sid=$(basename "$d")
  pdb="${sid}_ab_imgt.pdb"
  [ -f "$d/$pdb" ] || { echo "SKIP $sid (no pdb)"; continue; }
  if [ -f "$d/heavy-pred.csv" ] && [ -f "$d/light-pred.csv" ]; then
    ok=$((ok+1)); continue   # already done
  fi
  if proabc2 "$d" --structure "$pdb" --heavy-chain H --light-chain L --threshold 0.4 \
       >"$d/proabc2.log" 2>&1; then
    ok=$((ok+1))
  else
    echo "FAIL $sid"; tail -3 "$d/proabc2.log"; fail=$((fail+1))
  fi
done
echo "proABC-2 done: ok=$ok fail=$fail"
