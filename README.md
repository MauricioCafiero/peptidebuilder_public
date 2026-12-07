# PeptideBuilder

Design a peptide that binds a small molecule by deciding where the side chains should go first, and
working out the backbone afterwards.

The tool places amino-acid side-chain analogues around a ligand, scores each placement with a
machine learning interatomic potential, and then — this is the part that distinguishes it —
measures whether a real peptide backbone can actually reach from one placed side chain to the next
before committing to a sequence. Designs that ask for geometry no backbone can follow are rejected
at that stage, instead of being discovered to be wrong after an expensive folding calculation.

The result is a sequence with the right number of spacer residues in the right places, which can
then be co-folded with the ligand and the fold checked against what was asked for.

This repository accompanies the manuscript *A fragment-based model for designing peptides to bind
small molecules*. It holds the code, the designs, the per-leg analyses and the result tables. The
molecular dynamics trajectories are too large for git and live in a separate archive — see
[Data](#data).

---

## Contents

- [Data](#data)
- [What is here](#what-is-here)
- [Installation](#installation)
- [External repositories this depends on](#external-repositories-this-depends-on)
- [Reproducing a result](#reproducing-a-result)

---

## Data

The production trajectories are archived at Zenodo:

> **DOI: [10.5281/zenodo.24943915](https://doi.org/10.5281/zenodo.24943915)**

29 archives, one per designed peptide, 14.4 GiB in total. Each holds every leg of that peptide —
all fold lanes, starting ligand poses and replicate seeds — and per leg:

| file | what it is |
|---|---|
| `traj_wrapped.xtc` | the production trajectory, solute only |
| `traj_wrapped.pdb` | the matching topology; the `.xtc` cannot be read without it |
| `mmgbsa/complex.prmtop` | Amber topology, complex |
| `mmgbsa/receptor.prmtop` | Amber topology, peptide |
| `mmgbsa/ligand.prmtop` | Amber topology, ligand |

The three topologies are what make the free energies recomputable: a PDB carries elements and
connectivity but no charges, no Lennard-Jones terms and no Generalized Born radii.

The archives preserve this repository's directory layout, so extracting one **on top of a clone**
reconstitutes complete leg directories next to the analyses already here:

```sh
tar --use-compress-program=unzstd -xf octinoxate_s3_orig_f12.tar.zst -C /path/to/this/clone
# -> runs/octinoxate/md/s3_orig_f12*/prod_20ns/traj_wrapped.xtc, ...
```

Two index files in [`data/`](data) tie the two together:

- `MANIFEST.csv` — every leg: which archive holds it, its production directory, its MM/GBSA free
  energy and the number of frames that energy was computed over.
- `NAME_MAPPING.csv` — every leg mapped to the names used in the manuscript and in
  `PB_runs_accounting.xlsx`: peptide, co-folder, fold type, run type and seed. Leg directory names
  are internal and do not match the published peptide names; this file is the translation.
- `CHECKSUMS.sha256` — per-archive checksums.

MM/GBSA was run over **every frame** (`interval=1`): 20,000 frames per leg, except 30 legs whose
trajectories were returned pre-strided at 2,000 frames. Those are identifiable in `MANIFEST.csv` by
their `mmgbsa_frames` column, and their standard errors are correspondingly larger (~0.07 against
~0.04 kcal/mol). The means are unaffected — a uniform subsample of the same 20 ns.

## What is here

```
code/                 the pipeline
design/<mol>/         design json per shell, and the sequence table
results/<mol>/        MM/GBSA summaries, replicates, ligand slide, stability,
                      docking tables, GNINA reference, pair contacts, condensation
results/              the co-fold binding tables (markdown + pdf) and the docked-leg registry
runs/<mol>/
  folds/              backbones from every fold lane
  boltz/              co-fold outputs
  dock/               docked poses
  gnina/              rescoring bundles and scored poses
  figures_md/         per-leg renders of the medoid frame
  figures_shell*/     shell figures
  sequences/          placed side-chain geometries
  md/<leg>/           protein_fixed.pdb, ligand_prepped.sdf, md_contacts.csv, and per
                      production directory frame_medoid.pdb, frames_last.pdb and
                      mmgbsa/FINAL_RESULTS_MMPBSA.dat
data/                 the Zenodo index files
env/                  pinned environments
PB_runs_accounting.xlsx   the full run matrix, as used in the manuscript
```

Two measures reported per leg are worth distinguishing, because they are not interchangeable. In
`md_contacts.csv`, `residence_pct` is the fraction of frames whose ligand-to-peptide centre-of-mass
distance is within 10 Å, while `released_pct` is the fraction with no atom–atom contact under 4 Å.
A ligand held firmly at one end of an elongated peptide is never released yet scores low on
residence, because the far half of the peptide drags the centre of mass away. Release is the
shape-independent one; residence is only comparable within a single shell.

## Installation

```sh
git clone https://github.com/MauricioCafiero/peptidebuilder_public && cd peptidebuilder_public
```

Four environments, because the stages have incompatible requirements. `env/` holds them pinned as
used.

```sh
# design and scoring
python -m venv .venv && .venv/bin/pip install -r env/design.txt

# molecular dynamics and MM/GBSA -- must be conda: needs OpenFF/GAFF2 and AmberTools
conda env create -f env/openmm-md.yml

# docking
python -m venv dock-env && dock-env/bin/pip install -r env/dock-env.txt

# figure rendering -- PyMOL will not install from PyPI here
conda env create -f env/pymol-render.yml
```

Scripts find the repository root from their own location and read `OMD_ENV`, `BOLTZGEN_ROOT` and
`DOCK_ASSIST` from the environment.

## External repositories this depends on

The pipeline calls out to six other repositories. All are public.

| repository | provides | needed for |
|---|---|---|
| [MD_openmm](https://github.com/MauricioCafiero/MD_openmm) | the `omd` command line tool | **everything in the MD path** — `omd build`, `omd run`, `omd mmgbsa` |
| [BoltzGen_local](https://github.com/MauricioCafiero/BoltzGen_local) | BoltzGen designs and `run_md20.sh` | the BG33 / BGOX31 peptides and the co-folded baselines |
| [dock_assist](https://github.com/MauricioCafiero/dock_assist) | AutoDock Vina via `dockstring` | `code/vina_redock.py` |
| [gnina_local](https://github.com/MauricioCafiero/gnina_local) | GNINA CNNaffinity rescoring | the GNINA pose picks |
| [pepgraph](https://github.com/MauricioCafiero/pepgraph) | inverse-folding perplexity and its z score | the perplexity columns |
| [morph](https://github.com/MauricioCafiero/morph) | apo-to-cofold strain and surface patch changes | the strain columns |

A note on the first, because the names do not line up: the repository is **MD_openmm**, the python
package it installs is **`openmm_md`**, and it is installed editable rather than from PyPI:

```sh
git clone https://github.com/MauricioCafiero/MD_openmm && cd MD_openmm && pip install -e .
```

Nothing in `code/` that touches dynamics will run without it.

The cluster and Modal job drivers used to execute the campaign are **not** included here: they are
specific to the machines they ran on and would not work anywhere else. The per-leg tools they
called are all present.

## Reproducing a result

Taking one leg's free energy as the example:

```sh
# 1. from the root of a clone, extract the peptide's archive over it; the archives carry
#    the same runs/<molecule>/md/<leg>/ paths, so each leg directory is completed in place
tar --use-compress-program=unzstd -xf octinoxate_s3_orig_f12.tar.zst -C .

# 2. re-run MM/GBSA from inside the production directory -- never from the repository root,
#    because MMPBSA.py scatters its scratch (up to ~2 GB) into the working directory
cd runs/octinoxate/md/s3_orig_f12_dock1/prod_20ns
conda run -n openmm-md omd mmgbsa \
    --protein ../protein_fixed.pdb --ligand ../ligand_prepped.sdf \
    --traj traj_wrapped.xtc --topology traj_wrapped.pdb \
    --out-dir mmgbsa_check --no-auto-cofactors --run

# 3. compare against the published value, which the clone already carries at mmgbsa/
diff <(grep DELTA mmgbsa/FINAL_RESULTS_MMPBSA.dat) \
     <(grep DELTA mmgbsa_check/FINAL_RESULTS_MMPBSA.dat)
```

The protein and ligand inputs come from the clone, the trajectory and topology from the archive.
`omd mmgbsa` writes its own input file: single trajectory, GBn2, `igb=8`, `saltcon=0.15`,
`interval=1`, so all 20,000 production frames are used (2,000 for the pre-strided legs that ran on
Modal, which the dataset index marks). The archived prmtops let the calculation be re-run without
rebuilding the system, so a repeat should reproduce the published number exactly.

## License

Code is MIT, see [LICENSE](LICENSE). The archived data is CC-BY-4.0.
