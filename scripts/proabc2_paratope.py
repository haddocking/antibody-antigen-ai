#!/usr/bin/env python3
"""Turn proABC-2 predictions into the antibody paratope (chain-A active residues).

Reads heavy-pred.csv and light-pred.csv (proABC-2 output, run with --structure so
the PDB_resid column is present), keeps residues with pt >= threshold, and maps
their (chain, PDB_resid) to the merged chain-A numbering via <id>_abmap.csv.
Writes one line of space-separated chain-A residue numbers (the active list).
"""
import argparse, csv, os, sys


def load_map(abmap):
    """(chain, resid, icode) -> chainA number."""
    m = {}
    with open(abmap) as fh:
        for row in csv.DictReader(fh):
            m[(row["chain"], row["resid"], row["icode"])] = int(row["chainA"])
    return m


def active_from_pred(pred_csv, chain, m, threshold):
    out = []
    if not os.path.exists(pred_csv):
        return out
    with open(pred_csv) as fh:
        for row in csv.DictReader(fh):
            try:
                pt = float(row["pt"])
            except (KeyError, ValueError):
                continue
            if pt < threshold:
                continue
            resid = row.get("PDB_resid", row.get("Chothia", "")).strip()
            icode = ""
            if resid and not resid[-1].isdigit():
                resid, icode = resid[:-1], resid[-1]
            key = (chain, resid, icode)
            if key in m:
                out.append(m[key])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("abmap")
    ap.add_argument("heavy_pred")
    ap.add_argument("light_pred")
    ap.add_argument("out_actpass")
    ap.add_argument("--threshold", type=float, default=0.4)
    a = ap.parse_args()
    m = load_map(a.abmap)
    act = active_from_pred(a.heavy_pred, "H", m, a.threshold)
    act += active_from_pred(a.light_pred, "L", m, a.threshold)
    act = sorted(set(act))
    with open(a.out_actpass, "w") as fh:
        fh.write(" ".join(str(r) for r in act) + "\n\n")  # active line, empty passive line
    print(f"paratope active residues (chain A): {len(act)}")


if __name__ == "__main__":
    sys.exit(main())
