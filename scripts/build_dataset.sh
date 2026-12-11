#!/bin/bash
# Build the HADDOCK-ready antibody-antigen dataset from the ai-antibodies benchmark.
#
# Per complex (antibody chain A = AI-model ensemble, antigen chain B):
#   <SID>_r_u.pdb      antibody ensemble (ABlooper, ABodyBuilder2, AF2, IgFold top models)
#   <SID>_l_u.pdb      antigen (unbound; AF-DB model if staged, else bound crystal)
#   <SID>_ref.pdb      true-complex reference for caprieval
#   <SID>_ambig5.tbl   paratope(proABC-2) <-> epitope(true interface 5A)   AIRs
#   <SID>_ambig10.tbl  paratope(proABC-2) <-> epitope(true interface 10A)  AIRs
#   <SID>_unambig.tbl  body restraints (antibody H/L + multi-chain antigen)
#
# Usage: build_dataset.sh <ai-antibodies benchmark dir> <proABC-2 results dir> <output data dir>
#   <proABC-2 results dir> holds <SID>/heavy-pred.csv and <SID>/light-pred.csv.
set -u
SRC=$1; PRED=$2; OUT=$3
HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT"
thr=0.4
fail=0
for d in "$SRC"/*/; do
  cid=$(basename "$d")
  [[ "$cid" =~ ^[0-9a-z]{4}_ ]] || continue
  sid=${cid/_/}
  work=$(mktemp -d)
  python3 -I "$HERE/prep_complex.py" "$d" "$cid" "$sid" "$work" >/dev/null 2>&1 \
    || { echo "PREP FAIL $sid"; fail=1; rm -rf "$work"; continue; }
  od="$OUT/$sid"; mkdir -p "$od"
  ref="$work/${sid}_ref.pdb"
  cp "$work/${sid}_r_u.pdb" "$work/${sid}_l_u.pdb" "$ref" "$od/"

  # epitope (true interface) at 5 and 10 A -> antigen (segid B) actpass files
  for c in 5 10; do
    # actpass file: line 1 = active (epitope residues), line 2 = passive (empty)
    epi=$(haddock-restraints ti "$ref" $c 2>/dev/null \
      | grep -oE "resid [0-9]+ and segid B" | awk '{print $2}' | sort -un | tr '\n' ' ')
    printf '%s\n\n' "$epi" > "$work/epi${c}.act"
  done

  # body restraints: antibody (H/L) + antigen (multi-chain), combined
  { haddock3-restraints restrain_bodies "$work/${sid}_r_u_single.pdb"
    haddock3-restraints restrain_bodies "$work/${sid}_l_u.pdb"; } > "$od/${sid}_unambig.tbl" 2>/dev/null

  # paratope from proABC-2 -> chain-A active residues
  if [ -f "$PRED/$sid/heavy-pred.csv" ]; then
    python3 -I "$HERE/proabc2_paratope.py" "$work/${sid}_abmap.csv" \
      "$PRED/$sid/heavy-pred.csv" "$PRED/$sid/light-pred.csv" "$work/para.act" \
      --threshold $thr >/dev/null
  else
    echo "WARN no proABC-2 prediction for $sid (ambig tbls skipped)"; rm -rf "$work"; continue
  fi

  # ambiguous restraints: paratope(A) <-> epitope(B), at 5 and 10 A
  for c in 5 10; do
    haddock3-restraints active_passive_to_ambig "$work/para.act" "$work/epi${c}.act" \
      --segid-one A --segid-two B > "$od/${sid}_ambig${c}.tbl" 2>/dev/null
  done

  # surface scenario: paratope(A, active) <-> solvent-accessible antigen (B, passive).
  # accessibility is computed on the whole antigen so buried (e.g. inter-chain) residues drop out.
  ( cd "$work" && haddock3-restraints calc_accessibility -c 0.4 --export_to_actpass \
      "${sid}_l_u.pdb" >/dev/null 2>&1 )
  surf="$work/${sid}_l_u_passive_B.actpass"
  if [ -f "$surf" ]; then
    # restrict the antigen (segid B) side to CA/CB atoms to speed up this
    # low-information scenario (fewer distances per ambiguous restraint)
    haddock3-restraints active_passive_to_ambig "$work/para.act" "$surf" \
      --segid-one A --segid-two B 2>/dev/null \
      | sed 's/and segid B)/and segid B and (name CA or name CB))/g' \
      > "$od/${sid}_ambigsurf.tbl"
  fi
  rm -rf "$work"
done
echo "done (fail=$fail); complexes: $(ls "$OUT" | wc -l)"
