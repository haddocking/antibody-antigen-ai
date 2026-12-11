# antibody-antigen-ai

HADDOCK-ready antibody-antigen docking benchmark built from AI-generated
antibody models. Derived from the benchmark of
[`haddocking/ai-antibodies`](https://github.com/haddocking/ai-antibodies),
and set up to run with
[haddock-runner](https://github.com/haddocking/haddock-runner) through the
[benchmarking](https://github.com/haddocking/benchmarking) suite
(`docking_benchmarks/antibody_antigen_ai/`). It holds 82 complexes (see below).

## Layout

```
data/<ID>/
├── <ID>_r_u.pdb       antibody, chain A: ensemble of AI model top predictions (unbound)
├── <ID>_l_u.pdb       antigen, chain B (unbound)
├── <ID>_ref.pdb       true complex (A + B), reference for CAPRI evaluation
├── <ID>_ambig5.tbl    paratope <-> epitope AIRs, antigen interface at 5 A
├── <ID>_ambig10.tbl   paratope <-> epitope AIRs, antigen interface at 10 A
├── <ID>_ambigsurf.tbl paratope <-> solvent-accessible antigen surface AIRs
└── <ID>_unambig.tbl   body restraints (antibody H/L + multi-chain antigen)

scenarios/            docking scenarios (haddock-runner YAMLs) + their documentation
scripts/              dataset-building scripts
```

`<ID>` is the ai-antibodies complex id with its underscore removed (e.g.
`7b0b_H0-L0` → `7b0bH0-L0`), because haddock-runner groups a target by the
token before the first underscore.

The set has 82 complexes: the 83rd (`7phw_B0-C0`) is left out because proABC-2
cannot align its (unusual) light chain, so no paratope can be predicted.

## How the files are built

`scripts/build_dataset.sh <ai-antibodies dir> <proABC-2 results dir> <out>`:

- **Antibody (chain A)** — the top model of ABlooper, ABodyBuilder2, AlphaFold2
  and IgFold, each restricted to the residues common to all models and the
  reference, merged into one chain A with identical numbering, stacked into an
  ensemble PDB (`scripts/prep_complex.py`).
- **Antigen (chain B)** — the unbound antigen: the per-complex AlphaFold2 antigen
  model from ai-antibodies (`*_AF2_antigen_model.pdb`), sequence-aligned to the
  crystal antigen and renumbered to the reference chain-B numbering (extra termini
  and tags dropped). The reference keeps the bound-form crystal antigen.
- **Reference** — the true complex, numbered consistently with the ensemble.
- **Ambiguous restraints** — antibody paratope from
  [proABC-2](https://github.com/haddocking/proABC-2) (threshold 0.4, mapped to
  chain A via `<ID>_abmap.csv`), restrained to either the antigen true interface
  at 5 Å / 10 Å (`haddock-restraints ti`) or the whole solvent-accessible antigen
  surface (`haddock3-restraints calc_accessibility`, buried residues excluded),
  combined with `haddock3-restraints active_passive_to_ambig`.
- **Unambiguous restraints** — `haddock3-restraints restrain_bodies` on the
  antibody (keeps the two chains together) and on the antigen (keeps multi-chain
  antigens together), concatenated.

proABC-2 (needs HMMER + IGBLAST) is run on a cluster; see
`scripts/run_proabc2_tintin.sh`.

## Scenarios

Three docking scenarios are provided in [`scenarios/`](scenarios/), all with the
proABC-2 paratope on the antibody and differing in the antigen restraint:

- [`unbound_true-interface5A`](scenarios/unbound_true-interface5A.yaml) — antigen true interface at 5 Å
- [`unbound_loose-interface10A`](scenarios/unbound_loose-interface10A.yaml) — antigen true interface at 10 Å
- [`unbound_surface`](scenarios/unbound_surface.yaml) — whole solvent-accessible antigen surface

See [`scenarios/README.md`](scenarios/README.md) for the full description and how
to run them through the benchmarking suite.

## Citation

This dataset is derived from the antibody-antigen benchmark of:

> M. Giulini, C. Schneider, D. Cutting, N. Desai, C.M. Deane and A.M.J.J. Bonvin.
> Towards the accurate modelling of antibody−antigen complexes from sequence
> using machine learning and information-driven docking. *Bioinformatics* 40(10),
> btae583 (2024). doi:[10.1093/bioinformatics/btae583](https://doi.org/10.1093/bioinformatics/btae583)

Please also cite [HADDOCK3](https://github.com/haddocking/haddock3) and
[proABC-2](https://github.com/haddocking/proABC-2) when using this benchmark.
