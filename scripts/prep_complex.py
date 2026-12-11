#!/usr/bin/env python3
"""Preprocess one ai-antibodies complex into HADDOCK-ready antibody-antigen files.

Antibody  -> single chain A, ensemble of the AI method top models (unbound).
Antigen   -> single chain B, bound-form crystal antigen.
Reference -> A + B true complex, for caprieval.

Models and reference are restricted to their common residue set, then renumbered
identically, so caprieval numbering is consistent across the ensemble and the
reference. A map from the original (chain,resid+icode) to the merged chain-A
numbering is written for later remapping of proABC-2 paratope predictions.
"""
import argparse
import os
import sys

AB_METHODS = ["ABlooper", "ABodyBuilder2", "AF2", "IgFold"]


def model_path(cdir, cid, method):
    return os.path.join(cdir, f"{method}_{cid}_antibody_model_imgt.pdb")


def read_atoms(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(("ATOM", "HETATM")):
                out.append(ln)
    return out


def best_altloc(atoms):
    """Keep highest-occupancy altloc per (chain,resid,icode,atomname); blank the code."""
    chosen = {}
    for ln in atoms:
        key = (ln[21], ln[22:26], ln[26], ln[12:16])
        occ = ln[54:60]
        try:
            occ = float(occ)
        except ValueError:
            occ = 1.0
        if key not in chosen or occ > chosen[key][0]:
            chosen[key] = (occ, ln[:16] + " " + ln[17:])
    # preserve input order
    seen, res = set(), []
    for ln in atoms:
        key = (ln[21], ln[22:26], ln[26], ln[12:16])
        if key in chosen and key not in seen:
            seen.add(key)
            res.append(chosen[key][1])
    return res


def residue_order(atoms, chains):
    """Ordered list of (chain,resid4,icode) with a CA, filtered to `chains`."""
    order, seen = [], set()
    for ln in atoms:
        if ln[12:16] != " CA ":
            continue
        ch = ln[21]
        if ch not in chains:
            continue
        key = (ch, ln[22:26], ln[26])
        if key not in seen:
            seen.add(key)
            order.append(key)
    return order


def renumber_to_chainA(atoms, common_order, number_of):
    """Keep atoms whose residue is in common_order; set chain A; renumber per number_of."""
    out = []
    serial = 1
    for key in common_order:
        ch, resid4, icode = key
        newnum = number_of[key]
        for ln in atoms:
            if ln[21] == ch and ln[22:26] == resid4 and ln[26] == icode:
                nl = (
                    ln[:6]
                    + f"{serial:>5}"
                    + ln[11:21]
                    + "A"
                    + f"{newnum:>4} "
                    + ln[27:]
                )
                out.append(nl)
                serial += 1
    return out


def write_pdb(path, atom_blocks, ensemble=False):
    with open(path, "w") as fh:
        if ensemble:
            for i, atoms in enumerate(atom_blocks, 1):
                fh.write(f"MODEL     {i:>4}\n")
                fh.writelines(atoms)
                fh.write("ENDMDL\n")
        else:
            fh.writelines(atom_blocks[0])
        fh.write("END\n")


AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}


def antigen_crystal(path):
    """Crystal antigen renumbered to chain B (1..M, file order).

    Returns (atoms_B, order, number_of). order is the ordered residue keys
    (chain,resid4,icode); number_of maps each to its chain-B number.
    """
    atoms = best_altloc([a for a in read_atoms(path) if a.startswith("ATOM")])
    order = residue_order(atoms, {a[21] for a in atoms})
    number_of = {k: i for i, k in enumerate(order, 1)}
    out, serial = [], 1
    for key in order:
        ch, resid4, icode = key
        for ln in atoms:
            if ln[21] == ch and ln[22:26] == resid4 and ln[26] == icode:
                out.append(ln[:6] + f"{serial:>5}" + ln[11:21] + "B" + f"{number_of[key]:>4} " + ln[27:])
                serial += 1
    return out, order, number_of


def _chain_residues(atoms):
    """chain -> ordered list of (key, 1-letter, [atom lines]) for residues with a CA."""
    from collections import OrderedDict
    by_res = OrderedDict()
    for ln in atoms:
        key = (ln[21], ln[22:26], ln[26])
        by_res.setdefault(key, []).append(ln)
    chains = {}
    for key, lns in by_res.items():
        if not any(l[12:16] == " CA " for l in lns):
            continue
        aa = AA3TO1.get(lns[0][17:20].strip(), "X")
        chains.setdefault(key[0], []).append((key, aa, lns))
    return chains


def antigen_from_af2(af2_path, crystal_path, number_of):
    """Build the unbound antigen (chain B) from the AF2 model, renumbered to the
    crystal chain-B numbering by per-chain sequence alignment. Only AF2 residues
    aligning to a crystal residue are kept (extra termini / tags dropped)."""
    import difflib
    cry = _chain_residues(best_altloc([a for a in read_atoms(crystal_path) if a.startswith("ATOM")]))
    af2 = _chain_residues(best_altloc([a for a in read_atoms(af2_path) if a.startswith("ATOM")]))
    cry_chains, af2_chains = list(cry), list(af2)

    # pair each crystal chain with the best-matching AF2 chain
    def seq(lst): return "".join(x[1] for x in lst)
    used, pairs = set(), []
    for cc in cry_chains:
        best, bestr = None, -1.0
        for ac in af2_chains:
            if ac in used:
                continue
            r = difflib.SequenceMatcher(None, seq(cry[cc]), seq(af2[ac]), autojunk=False).ratio()
            if r > bestr:
                best, bestr = ac, r
        used.add(best); pairs.append((cc, best))

    out, serial = [], 1
    for cc, ac in pairs:
        cres, ares = cry[cc], af2[ac]
        sm = difflib.SequenceMatcher(None, seq(cres), seq(ares), autojunk=False)
        for i, j, n in sm.get_matching_blocks():
            for k in range(n):
                ckey = cres[i + k][0]
                bnum = number_of[ckey]
                for ln in ares[j + k][2]:
                    out.append(ln[:6] + f"{serial:>5}" + ln[11:21] + "B" + f"{bnum:>4} " + ln[27:])
                    serial += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("complex_dir")
    ap.add_argument("cid", help="original id, e.g. 7b0b_H0-L0")
    ap.add_argument("sid", help="sanitized id, e.g. 7b0bH0-L0")
    ap.add_argument("outdir")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    # 1. antibody models + reference antibody, common residue set
    model_atoms = {}
    for m in AB_METHODS:
        p = model_path(a.complex_dir, a.cid, m)
        model_atoms[m] = best_altloc([x for x in read_atoms(p) if x.startswith("ATOM")])
    tc = best_altloc([x for x in read_atoms(os.path.join(a.complex_dir, f"{a.cid}_true_complex.pdb")) if x.startswith("ATOM")])

    orders = {m: residue_order(model_atoms[m], {"H", "L"}) for m in AB_METHODS}
    orders["ref"] = residue_order(tc, {"H", "L"})
    common_set = set(orders["ABlooper"])
    for k in list(orders):
        common_set &= set(orders[k])
    # canonical order: H then L, numeric then icode, from reference order
    def sort_key(k):
        ch, resid4, icode = k
        return (0 if ch == "H" else 1, int(resid4), icode)
    common_order = sorted(common_set, key=sort_key)
    number_of = {k: i for i, k in enumerate(common_order, 1)}

    # 2. ensemble of the method top models (chain A, common numbering)
    ens_blocks = [renumber_to_chainA(model_atoms[m], common_order, number_of) for m in AB_METHODS]
    write_pdb(os.path.join(a.outdir, f"{a.sid}_r_u.pdb"), ens_blocks, ensemble=True)
    # single model for body restraints
    write_pdb(os.path.join(a.outdir, f"{a.sid}_r_u_single.pdb"), [ens_blocks[0]])

    # 3. reference antibody part (chain A, same numbering)
    ref_ab = renumber_to_chainA(tc, common_order, number_of)

    # 4. antigen (chain B): crystal for the reference, AF2 model for the unbound input
    crystal_path = os.path.join(a.complex_dir, f"{a.cid}_antigen.pdb")
    ag_ref, _order, ag_number_of = antigen_crystal(crystal_path)
    af2_path = os.path.join(a.complex_dir, f"{a.cid}_AF2_antigen_model.pdb")
    ag_unbound = antigen_from_af2(af2_path, crystal_path, ag_number_of)
    # contiguous atom serials for the unbound antigen
    ag_ser, serial = [], 1
    for ln in ag_unbound:
        ag_ser.append(ln[:6] + f"{serial:>5}" + ln[11:]); serial += 1
    write_pdb(os.path.join(a.outdir, f"{a.sid}_l_u.pdb"), [ag_ser])

    # 5. reference target A+B (crystal antigen)
    ref_atoms = ref_ab + ag_ref
    # renumber atom serials contiguous
    ref_ser, serial = [], 1
    for ln in ref_atoms:
        ref_ser.append(ln[:6] + f"{serial:>5}" + ln[11:])
        serial += 1
    write_pdb(os.path.join(a.outdir, f"{a.sid}_ref.pdb"), [ref_ser])

    # 6. paratope map original (chain,resid,icode) -> chain-A number
    with open(os.path.join(a.outdir, f"{a.sid}_abmap.csv"), "w") as fh:
        fh.write("chain,resid,icode,chainA\n")
        for k in common_order:
            fh.write(f"{k[0]},{int(k[1])},{k[2].strip()},{number_of[k]}\n")

    # 7. representative antibody model (H/L, original IMGT) for proABC-2 on tintin
    rep = best_altloc([x for x in read_atoms(model_path(a.complex_dir, a.cid, 'ABodyBuilder2')) if x.startswith('ATOM')])
    with open(os.path.join(a.outdir, f"{a.sid}_ab_imgt.pdb"), "w") as fh:
        fh.writelines([ln for ln in rep if ln[21] in ("H", "L")])
        fh.write("END\n")

    print(f"{a.sid}: common residues={len(common_order)} antigen written OK")


if __name__ == "__main__":
    sys.exit(main())
