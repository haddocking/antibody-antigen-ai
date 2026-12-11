# Docking scenarios

HADDOCK3 docking scenarios for this benchmark, as [haddock-runner](https://github.com/haddocking/haddock-runner)
input files. They are the reference copies of the scenarios in the
[benchmarking](https://github.com/haddocking/benchmarking) suite
(`docking_benchmarks/antibody_antigen/`), which is where they are meant to be run
(see [Running](#running)).

All scenarios use the same inputs and protocol and differ only in the ambiguous
restraints:

- **molecules** — `_r_u` (antibody, chain A: ensemble of AI model top predictions)
  and `_l_u` (antigen, chain B).
- **unambiguous restraints** — `_unambig.tbl` (body restraints keeping the two
  antibody chains, and any multi-chain antigen, together).
- **protocol** — `rigidbody` → `seletop` (200) → `flexref` (tolerance 25) →
  `emref` → `clustfcc` → `seletopclusts` (top 4), with a `caprieval` against
  `_ref.pdb` after every stage.

In every scenario the **antibody paratope** (active residues) comes from
[proABC-2](https://github.com/haddocking/proABC-2) (probability threshold 0.4).
The scenarios differ in how the **antigen** side is defined.

| Scenario | File | Antigen restraint |
| --- | --- | --- |
| `unbound_true-interface5A` | [`unbound_true-interface5A.yaml`](unbound_true-interface5A.yaml) | True interface, 5 Å cutoff (`_ambig5.tbl`) |
| `unbound_loose-interface10A` | [`unbound_loose-interface10A.yaml`](unbound_loose-interface10A.yaml) | True interface, looser 10 Å cutoff (`_ambig10.tbl`) |
| `unbound_surface` | [`unbound_surface.yaml`](unbound_surface.yaml) | Whole solvent-accessible surface (`_ambigsurf.tbl`) |

### unbound_true-interface5A

Paratope restrained to the antigen true interface defined with a 5 Å cutoff — a
tight, well-defined epitope.

### unbound_loose-interface10A

Same, but the antigen interface is defined with a looser 10 Å cutoff, giving a
broader epitope.

### unbound_surface

No epitope information: the paratope is restrained to the whole
solvent-accessible surface of the antigen. Accessibility is computed on the
complete antigen (`haddock3-restraints calc_accessibility`, relative side-chain
cutoff 0.4), so residues buried in the antigen — including the inter-chain
interfaces of multi-chain antigens — are excluded. The antigen side of these
restraints is limited to CA/CB atoms to speed up this low-information run.
Because the epitope is unknown, 10000 rigid-body models are generated and
clustered (FCC), the top 10 of each cluster are refined, and the top 4 of each
cluster are kept.

## Running

The scenarios are run through the benchmarking suite, which stages this dataset
and dispatches the jobs:

```bash
git clone https://github.com/haddocking/benchmarking.git
cd benchmarking
bash setup.sh                                          # installs HADDOCK3 + haddock-runner, stages datasets
./run.sh docking_benchmarks/antibody_antigen/unbound_loose-interface10A.yaml
```

To run a copy here instead, point `input_list` at an `antibody-antigen-input.txt`
listing the absolute paths of `data/*/*.{pdb,tbl}`, and invoke `haddock-runner`
on the chosen YAML.
