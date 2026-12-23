# CryptiScan Pipeline

End-to-end pipeline for predicting cryptic binding sites, designing point mutations with ESM-1v, building them with PDBFixer + OpenMM, generating matched mutant and wild-type conformational ensembles with SAM2, and quantifying the cryptic pocket with fpocket.

```mermaid
flowchart TB
    subgraph row1 [" "]
        direction LR
        A([PDB / .pdb]) --> B[Fetch + Cleanup] --> C[Chain Selection] --> D[Cryptic Prediction] --> E[ESM-Scan] --> F[Mutagenesis<br/>PDBFixer + OpenMM]
    end
    subgraph row2 [" "]
        direction LR
        G[SAM2 Validation] --> H[Mutant + WT Ensembles] --> I[Clustering] --> J[Pocket Quantification] --> K[Figures + Report] --> L([Archive .zip])
    end
    row1 --> row2
```

The pipeline runs fully locally inside an Apptainer container (`pipeline_local.sif`), which you build once from this repository plus the model weights archived on Zenodo. After the build, all scripts, dependencies, and model weights are packaged in the image. Internet access is then only required if downloading structures from RCSB; providing a local `.pdb` file path allows fully offline execution.

**Archive (Zenodo):** [10.5281/zenodo.23527537](https://doi.org/10.5281/zenodo.23527537)
— prebuilt image, launcher, definition file, and the scripts-plus-weights archive.

---

## Prerequisites

- **Linux** (x86_64)
- **Apptainer** (or Singularity), with `sudo` or `--fakeroot` rights for the one-time build
- **~70 GB free disk space** for the build, and internet access during the build
- **An NVIDIA GPU with driver ≥ 525 is recommended, but not required.** Without
  one — or with one the pinned PyTorch build has no kernels for — every stage
  still runs on CPU; see [Running without a GPU](#running-without-a-gpu).

Measured peak memory for the 175-residue benchmark chain (larger chains need
more, mainly in the two language-model stages):

| Stage | Host RAM | GPU memory |
|---|---|---|
| Crypticity (ProtT5) | 7.3 GB | 5.1 GB |
| ESM-1v scan | 10.1 GB | 2.0 GB |
| Ensemble generation (aSAM) | 1.7 GB | 2.0 GB |

An **8 GB** card is therefore enough; 16 GB of host RAM is comfortable. The
pinned PyTorch build covers compute capabilities sm_50–sm_90.

No licence keys are needed. CUDA 12.5, PyTorch 2.4, ESM-1v, ProtT5-XL, SAM2, PDBFixer + OpenMM, and fpocket are all installed inside the container during the build.

---

## Quick Start

There are two ways to get a working image. **Option A** downloads the prebuilt
one and skips the build entirely; **Option B** builds it yourself from the
definition file. Both end at the same `Run` step.

---

## Option A — use the prebuilt image (fastest)

Download the image and the launcher from Zenodo
([10.5281/zenodo.23527537](https://doi.org/10.5281/zenodo.23527537)):

```bash
wget -O pipeline_local.sif \
  "https://zenodo.org/records/23527537/files/pipeline_local.sif?download=1"
wget -O launch_pipeline_local.sh \
  "https://zenodo.org/records/23527537/files/launch_pipeline_local.sh?download=1"
chmod 0644 pipeline_local.sif
chmod +x launch_pipeline_local.sh
apptainer test pipeline_local.sif       # optional: re-runs the image self-tests
```

Both files are required. All scripts and model weights are inside the image, but
`launch_pipeline_local.sh` runs on the host and drives it, so the image on its
own will not run. No separate weights download is needed on this path.

Then go to [Run](#4-run).

---

## Option B — build the image yourself

### 1. Get the code

```bash
git clone https://github.com/singhnitink/CryptiScan.git
cd CryptiScan/pipeline
```

Run every command below from this `pipeline/` directory.

### 2. Download the model weights (~15 GB) from Zenodo

The weights are too large for GitHub and are archived on Zenodo ([10.5281/zenodo.23527537](https://doi.org/10.5281/zenodo.23527537)). The archive also contains the driver scripts, so unzipping it populates `required_files_weights/` completely.

```bash
wget -O required_files_weights.zip "https://zenodo.org/records/23527537/files/required_files_weights.zip?download=1"
md5sum required_files_weights.zip     # compare against the MD5 shown on the Zenodo record
unzip -o required_files_weights.zip   # fills required_files_weights/
```

Check the download:

```bash
du -sh required_files_weights          # ~15 GB expected
find required_files_weights -type l    # should return nothing (no broken symlinks)
```

### 3. Build the container (one time)

```bash
sudo apptainer build pipeline_local.sif pipeline_local.def
chmod 0644 pipeline_local.sif
```

Build from `pipeline/`: the recipe copies `required_files_weights/testdata/2wgb.pdb` into the image as test data.

Without `sudo`, use `apptainer build --fakeroot pipeline_local.sif pipeline_local.def` if your system allows it. To replace an existing image, add `--force`.

If `/tmp` is small, point the build to a larger disk:

```bash
sudo -E APPTAINER_TMPDIR=/path/to/large_disk apptainer build pipeline_local.sif pipeline_local.def
```

The build ends by running the image's self-tests, which include two real point mutations (F121R, G124R) on the 2WGB sample chain. Re-run them at any time with:

```bash
apptainer test pipeline_local.sif
```

### 4. Run

```bash
bash launch_pipeline_local.sh
```

Edit the target protein and other parameters at the top of `launch_pipeline_local.sh` (see below).

---

## Configuration Options

Every setting can be given **either** by editing the top of
`launch_pipeline_local.sh` **or** as an environment variable of the same name.
The environment wins, so no edit is needed for a one-off run:

```bash
PDB=1LZT CHAIN=P DEVICE=cpu FRAMES=100 bash launch_pipeline_local.sh
```

The settings, with their defaults:

```bash
PDB="${PDB:-2WGB}"             # PDB code or path to a local .pdb file
CHAIN="${CHAIN:-auto}"         # Target chain, or "auto" for the first one present
DEVICE="${DEVICE:-auto}"       # auto | cuda | cpu
SEED="${SEED:-20261218}"       # RNG seed shared by both ensembles
TOP="${TOP:-5}"                # Number of cryptic residues to mutate
MODE="${MODE:-combined}"       # "combined" = one multi-mutant; "independent" = N separate mutants
STRATEGY="${STRATEGY:-esm}"    # Mutation strategy ("esm")
MUTATION_SET="${MUTATION_SET:-charged_polar}"   # charged_polar | charged | polar | all | "ASP,GLU,..."
FRAMES="${FRAMES:-2000}"       # Conformations per ensemble
TEMPERATURE="${TEMPERATURE:-300}"   # Kelvin, passed to aSAM as -T
N_CLUSTERS="${N_CLUSTERS:-10}" # Number of clusters for the aSAM ensemble
PCA_DIM="${PCA_DIM:-10}"       # Number of PCA components for clustering
JOBNAME="${JOBNAME:-<pdb>_local}"   # Output folder prefix
CONTAINER="${CONTAINER:-<script dir>/pipeline_local.sif}"
```

To see what an invocation resolves to without running anything:

```bash
DRYRUN=1 PDB=1LZT CHAIN=P bash launch_pipeline_local.sh
```

### Choosing the chain

`CHAIN=auto` (the default) takes the first chain present in the structure and
reports which one it chose and what the alternatives were. There is no
guarantee that a given entry contains a chain `A`, so name the chain you want
whenever the file holds more than one. Asking for a chain that is not there
stops the run at stage 2 and lists the ones that are.

### Running without a GPU

`DEVICE=auto` tests whether the GPU can actually execute a kernel and falls
back to CPU if it cannot. That test matters: a card whose architecture the
pinned torch build has no kernels for still reports itself as available, and
the run would otherwise fail several minutes into a stage. `DEVICE=cpu` forces
the CPU path.

Every stage runs on CPU. Stages 7–8 (ensemble generation) are the slow ones at
roughly two minutes per frame, so lower `FRAMES` accordingly — the default of
2000 is sized for a GPU.

Before running stage 1, the launcher validates that `pipeline_local.sif` exists, matches required dependencies, and has readable weights.

### Smoke test

A short CPU run that exercises stages 1–9 without a GPU and finishes in
minutes:

```bash
CUDA_VISIBLE_DEVICES="" DEVICE=cpu FRAMES=4 BATCH=2 PDB=2WGB bash pipeline/launch_pipeline_local.sh
```

### Tests

The test suite needs only bash and Python 3 — no pytest, no container, no GPU:

```bash
bash tests/run_tests.sh
```

---

## BioEmu2 ensembles (alternative image)

`pipeline_local_bioemu.def` and `launch_pipeline_local_bioemu.sh` are the
pipeline described above with one change: the mutant and wild-type ensembles
(stages 7 and 8) are generated by [BioEmu2](https://github.com/microsoft/bioemu2)
instead of aSAM. Every other stage runs the same script in the same pinned
environment. The aSAM recipe, launcher and image are not affected, and the two
images can sit side by side.

BioEmu2 is **started from the structure**, as aSAM is: the mutant ensemble
from the mutant built in stage 6, the wild-type ensemble from the curated
chain. Each frame is an independent sample of where that structure could be
after a time lag, `LAG_NS`. See [the time lag](#the-time-lag) for what that
number is and is not.

### Build and run

```bash
cd pipeline
bash download_weights.sh --bioemu      # the usual weights, plus the 2.0 GB BioEmu2 checkpoint
apptainer build --fakeroot pipeline_local_bioemu.sif pipeline_local_bioemu.def
bash launch_pipeline_local_bioemu.sh
```

Everything in [Configuration Options](#configuration-options) applies, except
`TEMPERATURE`, which BioEmu2 does not have. `DRYRUN=1` works the same way.

### What is different from the aSAM pipeline

| | aSAM (`launch_pipeline_local.sh`) | BioEmu2 (`launch_pipeline_local_bioemu.sh`) |
|---|---|---|
| What the ensemble stage is given | the structure | the same structure, and a time lag |
| The one physical dial | `TEMPERATURE` | `LAG_NS` |
| Atoms missing from the wild-type chain | tolerated | rebuilt and relaxed first (`complete_structure.py`, stage 6's procedure); BioEmu2 needs every heavy atom |
| Alignment | none | none needed; `MSA` is optional |
| GPU | optional | **required** for stages 7–8; `DEVICE` still governs stages 1–6 |
| GPU requirement | driver ≥ 525 | compute capability ≥ 7.5, driver from the 580 series (CUDA 13 build) |
| Seed | set in the interpreter that calls aSAM | passed to BioEmu2; a run repeats with the same `SEED` and `BATCH` |
| Frames | all analyzed | those failing BioEmu2's physicality check are dropped before stage 9 |
| Network at run time | RCSB download in stage 1 only | the same; BioEmu2 itself makes no request |

To build for an older driver or a V100-class GPU, set `BIOEMU_EXTRA=cuda12` in
`pipeline_local_bioemu.def`, which installs BioEmu2's CUDA 12.6 build instead.
Only the default CUDA 13 build has been built and run here (driver 580.196).
Whichever is built, the launcher's self-test is what decides whether a given
machine can run it.

### Settings added by this launcher

| Setting | Default | Meaning |
|---|---|---|
| `BIOEMU_START` | `structure` | `structure`: start each ensemble from its structure. `sequence`: give BioEmu2 the sequence and an alignment only (see below) |
| `LAG_NS` | `1000` | the time lag in nanoseconds, with `BIOEMU_START=structure` |
| `BATCH` | `32` | frames denoised together. Lower it if stage 7 runs out of GPU memory |
| `PHYSICALITY_FILTER` | `high_quality` | BioEmu2 check a frame must pass to be kept: `high_quality`, `high_quality_per_residue`, `no_violations`, or `no_filter` to keep every frame |
| `FOLD_CHECK_MAX` | `6.0` | Å. See [the fold check](#the-fold-check); `0` switches it off |
| `MSA` | `single` | `single`, or the path to an A3M alignment of the wild-type chain |

`FRAMES` is the number of frames *generated* per ensemble. The number analyzed
can be lower, and can differ between mutant and wild type; the report gives
both.

### The time lag

BioEmu2 is a generative model: it does not run a simulation, and a frame costs
the same to generate at any lag. The lag is an *input*. The model was trained
on pairs of molecular-dynamics frames a known time apart, so given a structure
and a lag it produces, in one step, a structure the first could have become
after that long. A longer lag lets the frames spread further from the start;
a very long one forgets the start altogether. The frames of an ensemble are
independent samples at one lag, not a trajectory.

BioEmu2's authors recommend 1 to 1000 ns, the range the model was mostly
trained on. The default is 1000 ns. Measured on the 2WGB chain (median Cα RMSD
of 16 frames to the structure they started from):

| | 1 ns | 10 ns | 100 ns | 1000 ns |
|---|---|---|---|---|
| wild type | 1.6 Å | 1.9 Å | 2.2 Å | 2.8 Å |
| mutant (five substitutions) | 1.6 Å | 2.0 Å | 2.3 Å | 3.2 Å |

At 1000 ns the spread around the input is about that of the aSAM ensemble: in
a full run of 2,000 frames per ensemble the median was 2.6 Å for the wild type
and 2.7 Å for the mutant, against 2.6 Å for both aSAM ensembles. Whatever
value is used, use the same one for every run you compare, and report it.

### Starting from the sequence instead

`BIOEMU_START=sequence` uses BioEmu2's other mode, equilibrium sampling, in
which it is given the sequence and an alignment and **not** the structure.
Nothing then ties the ensemble to the deposited conformation but the model.

> With the sequence alone (`MSA=single`) this did **not** reproduce the fold
> of the 2WGB chain: every frame passed BioEmu2's geometry check, and none
> came within 15 Å Cα RMSD of the crystal structure. With an 8,455-sequence
> alignment the closest of 64 frames was 4.1 Å away and the median 5.5 Å.
> Started from the structure, the median is 2.6 Å with or without an
> alignment, which is why that is the default.

In this mode an alignment is what makes the difference. It is an A3M file
whose first row is the wild-type chain exactly as it enters the pipeline: the
residues present in the structure, in order, ungapped (that row is the first
line of `wt_ensemble_bioemu2/alignment.a3m` in the archive of any run). One
file serves both ensembles; for the mutant only its first row is changed. The
launcher never contacts a server. Getting an alignment is a separate,
deliberate step:

```bash
# Sends the chain's sequence, and nothing else, to the public ColabFold server.
bash fetch_colabfold_alignment.sh 2wgb.pdb A 2wgb_A.a3m
PDB=2WGB BIOEMU_START=sequence MSA=2wgb_A.a3m bash launch_pipeline_local_bioemu.sh
```

If the sequence must not leave the machine, make the file against a local
sequence database instead.

### The fold check

After each ensemble the launcher prints how close it comes to the input
structure: the Cα RMSD, after superposition, of the closest, median and farthest
frame. If **no wild-type frame** is within `FOLD_CHECK_MAX` Å, the run still
finishes and archives everything, but lists stage 8 as failed and exits 2: a
reference ensemble that does not contain the input fold is not a reference.
For the mutant the same finding is printed and not counted as a failure, since
the mutations are chosen to destabilize the closed state. Started from the
structure, this check is expected to pass; it exists for the sequence mode,
and as a guard against a model that does not hold a given fold. The numbers
are in the report and in `*_bioemu2/sampling.json`. To check an ensemble
yourself:

```bash
vmd -dispdev text -e tests/container/ensemble_rmsd_to_input.tcl \
    -args wt_ensemble.top.pdb wt_ensemble.traj.dcd 2wgb.pdb rmsd.csv
```

### Additional output

```
├── wt_start.pdb                     wt_input.pdb with its missing side chains rebuilt and
│                                    relaxed: what the wild-type ensemble starts from
├── input/alignment.a3m              The alignment file as given (only with MSA=<file>)
├── ensemble_output_bioemu2/         BioEmu2's own output for the MUTANT:
│   ├── samples.xtc, topology.cif        every generated frame, unfiltered, numbered from 1
│   ├── physicality.json                 passed / rejected, and why, per generated frame
│   ├── alignment.a3m, system.yaml       exactly what BioEmu2 was given
│   └── sampling.json                    start, lag, seed, batch, frames kept, fold check, BioEmu2 commit
└── wt_ensemble_bioemu2/             The same for the WILD TYPE
```

`ensemble_output.top.pdb` / `.traj.dcd` and `wt_ensemble.*` hold the frames that
were kept, in the convention the rest of the pipeline reads (chain A, residues
numbered from 0), so they are used exactly as the aSAM ones are.

Two things about the starting structures are worth knowing. Where the
deposited chain has a break, BioEmu2 is told the chain is continuous, as aSAM
is, and closes the gap in every frame; the run and the report say where, both
as the input names the residue and as a position in the ensemble files. And
where the deposited chain lacks side-chain atoms, both starting structures get
them the same way: stage 6 rebuilds and relaxes them in the mutant, and the
same stage 6 script, run on the wild type without a mutation, does so there
(`wt_start.pdb`). Only those side chains move; every other atom of the wild
type, the backbone included, stays where it was deposited. This adds about
ten minutes to stage 8 when a side chain is missing, with the default
`MUTATE_THREADS=1`. Placing the atoms without relaxing them is not enough: on
2WGB it left a rebuilt arginine with a carbon 2.1 Å from a leucine carbon.

### Measured on one machine

RTX 4090 (24 GB), the 175-residue 2WGB chain: the self-test takes about 13 s;
64 frames at `BATCH=32` take about 140 s (2.2 s per frame), at any lag; a
16-frame ensemble at `BATCH=8` peaked at 3.6 GB of GPU memory. Two runs with
the same `SEED` and `BATCH` gave bit-identical coordinates, with the
container's network on or off. BioEmu2's authors report an 80 GB A100 as the
smallest card they tested, so larger proteins may need a smaller `BATCH`.

A full run with the defaults (2 × 2,000 frames, five substitutions) took
3 h 21 min: 72 min for each ensemble, and the rest mostly stage 6. All 2,000
frames of each ensemble passed the physicality check. The same target took
about 1 h 40 min with the aSAM image.

`tests/container/check_bioemu2.sh` repeats these checks against a built image.

### Compared with aSAM on one target

2WGB chain A, defaults, 2,000 frames per ensemble. Stages 1-6 chose the same
five substitutions in both runs, and the two engines started from
byte-identical mutant and wild-type structures.

| | aSAM | BioEmu2 |
|---|---|---|
| Wild type, frames with the pocket open | 52.9 % | 8.8 % |
| Mutant, frames with the pocket open | 94.5 % | 80.5 % |
| Wild type, mean cryptic-pocket volume | 199 Å³ | 27 Å³ |
| Mutant, mean cryptic-pocket volume | 576 Å³ | 449 Å³ |
| Mutant − wild type, cryptic-pocket volume | +378 ± 7 Å³ | +423 ± 6 Å³ |
| Mutant − wild type, all pockets on the protein | +305 ± 29 Å³ | +108 ± 26 Å³ |
| Median Cα RMSD to the start, wild type / mutant | 2.6 / 2.6 Å | 2.6 / 2.7 Å |
| Heavy-atom pairs closer than 2.5 Å per frame, wild type / mutant | 12.7 / 14.1 | 2.2 / 3.2 |

± is one standard error. Both engines find that the substitutions open the
pocket. They differ in how often the wild type is already open, and in how
tightly the frames are packed: the structures both started from have no
heavy-atom pair closer than 2.5 Å. This is one target and one seed, not a
benchmark. `tests/container/compare_engines.sh` produces every number above
from the two archives.

### License

BioEmu2 and its checkpoint are MIT. The GPU kernels it needs
(`cuequivariance-ops`) are under an NVIDIA proprietary license. Read
[THIRD_PARTY.md](THIRD_PARTY.md#the-bioemu2-image) before redistributing a
built image; the statement below that every component is redistributable was
written about the aSAM image.

---

## Output Structure

Results are packaged into `<jobname>_<timestamp>.zip`:

```
<jobname>_<timestamp>/
├── 1jwp_raw.pdb                     Downloaded raw entry from RCSB
├── 1jwp_protein.pdb                 Cleaned protein (all chains)
├── 1jwp_ligands/PO4_A1.pdb          Extracted ligands (one file per residue)
├── 1jwp_prep.json                   Summary of cleaned/dropped residues
├── 1jwp.pdb                         Target chain used for all pipeline stages
├── 1JWP_A_cryptic.json              Predicted cryptic residue positions and probabilities
├── 1jwp_esm_summary.csv             ESM scores for tested substitutions
├── 1jwp_top5_esm_mutant.pdb         Relaxed mutant structure (PDBFixer + OpenMM)
├── mutate_<RES><num>.log            Per-mutation log: energies, mobile atoms, fixed-atom drift
├── sam2_input.pdb                   Structure validated for SAM2
├── ensemble_output.*                SAM2 ensemble of the MUTANT (trajectory and topology)
├── wt_ensemble.*                    Matched SAM2 ensemble of the WILD TYPE (same settings)
├── ensemble_clusters/
│   ├── clustering/cluster_representatives.dcd   Representative frame per cluster
│   ├── clustering/cluster_representatives.json  Cluster assignments and population counts
│   └── cluster_meta.sh              Summary counts
├── pocket_analysis/                 Per-frame cryptic-pocket volumes for both ensembles (fpocket)
├── figures/                         Figures and statistics table (stats_summary.csv)
├── 1JWP_manifest.json               Run metadata and configuration snapshot
├── 1jwp_local_report.txt            Plaintext summary of the run
├── 1JWP_A_wildtype.fasta            Wild-type sequence of the target chain
└── 1JWP_A_mutant.fasta              Mutated sequence
```

### Key Pipeline Details

- **Cleanup:** Non-standard residues, water molecules, and alternate atom locations are processed with MDAnalysis. Ligands are saved individually in `<pdb>_ligands/` for reference.
- **Chain isolation:** Downstream steps run strictly on the single designated chain (`CHAIN`). Isolating the chain prevents multi-chain coordinate flattening during SAM2 simulation.
- **Mutagenesis:** PDBFixer swaps the residue and builds the new side chain; any heavy atoms missing elsewhere in the chain are rebuilt too. OpenMM then relaxes the structure (Amber14 force field, GBn2 implicit solvent): minimise, anneal 300 → 600 → 300 K, minimise again. Only the side chains of the mutated (and rebuilt) residues and the hydrogens move; the backbone and every other atom stay fixed. Hydrogens are removed before writing, chain IDs and residue numbers are kept, and a fixed random seed makes runs reproducible. In `combined` mode mutations are applied one after another, each relaxed in the presence of the previous ones.
- **SAM2 pre-check:** Before running conformational sampling, stage 5b verifies standard atom naming, chain consistency, and CA completeness on the mutant structure.

---

## Project Structure

| File / Directory | Description |
|---|---|
| `launch_pipeline_local.sh` | Main pipeline bash launcher script |
| `pipeline_local.def` | Apptainer recipe definition |
| `pipeline_local.sif` | Container image (~15 GB). Download prebuilt (Option A) or build it (Option B). Not stored in this repository. |
| `launch_pipeline_local_bioemu.sh` | The same launcher with BioEmu2 ensembles; see [BioEmu2 ensembles](#bioemu2-ensembles-alternative-image) |
| `pipeline_local_bioemu.def` | Recipe for the BioEmu2 image, `pipeline_local_bioemu.sif` |
| `fetch_colabfold_alignment.sh` | Optional, for the BioEmu2 launcher: fetches an alignment for one chain from the public ColabFold server (sends its sequence there) |
| `download_weights.sh` | Alternative: fetches weights from the original sources instead of Zenodo (`--bioemu` adds the BioEmu2 checkpoint) |
| `SHA256SUMS` | Expected SHA-256 of every weight file; read by `download_weights.sh` |
| `required_files_weights/` | Scripts (in this repository) + model weights (from Zenodo, or `download_weights.sh`) |
| `THIRD_PARTY.md` | Licence of every third-party component in the image |

### Container Scripts & Environments

The container uses four isolated Python environments, so that no tool's dependencies can move the pinned PyTorch / MDTraj / NumPy stack:

| Environment | Path | Packages |
|---|---|---|
| `main` | `/opt/conda` | PyTorch 2.4 (CUDA 12.4), ESM-1v, ProtT5, SAM2, MDTraj (`numpy==1.26.4`) |
| `prep` | `/opt/conda/envs/prep` | MDAnalysis 2.7.0, SciPy (used for structure cleanup and clustering) |
| `mutate` | `/opt/conda/envs/mutate` | PDBFixer + OpenMM from conda-forge (exact versions recorded in `/opt/pipeline/MUTATE_VERSION.txt`) |
| `analysis` | `/opt/conda/envs/analysis` | fpocket (build recorded in `/opt/pipeline/FPOCKET_VERSION.txt`) |

The BioEmu2 image has no SAM2 in `main` and a fifth environment, `bioemu`
(`/opt/conda/envs/bioemu`): BioEmu2 with PyTorch 2.13 and NumPy 2.4, which
cannot share an interpreter with the PyTorch 2.4 that ESM-1v needs. Its
versions are recorded in `/opt/pipeline/BIOEMU2_VERSION.txt`.

#### Core scripts in `required_files_weights/`:
- `run_pipeline.py`: Orchestrates stages 1 through 6.
- `predict_cryptic_local.py`: Local ProtT5 cryptic pocket predictor.
- `cryptobank_model_loader.py`: Classification head architecture for ProtT5 embeddings.
- `esm_scanner.py`: ESM-1v in silico mutagenesis scanner.
- `openmm_mutate.py`: Point mutation with PDBFixer and side-chain relaxation with OpenMM.
- `clean_structure.py`: MDAnalysis structure parsing and chain isolation.
- `asam_cluster_analysis.py`: PCA and k-means clustering of SAM2 trajectories.
- `bioemu2_ensemble.py`: BioEmu2 image only. Generates an ensemble with BioEmu2, by default starting from the structure, and writes it in the convention the stages above read.
- `complete_structure.py`: BioEmu2 image only. Rebuilds the side chains missing from the wild-type chain and relaxes them by running stage 6's script without a mutation, so that BioEmu2 can start from it; moves nothing else, and checks that on its result.
- `bioemu2_lock_to_constraints.py`: BioEmu2 image only. Build-time helper that pins BioEmu2's dependencies to its `uv.lock`.
- `cryptic_pocket_analysis.py`: Guided fpocket quantification of the cryptic pocket in both ensembles.
- `plot_cryptiscan.py`: Figures and statistics.
- `make_report.py`: Generates the summary report and FASTA files.

---

## Mutation Selection with ESM-Scan

ESM-Scan uses the ESM-1v protein language model to score substitutions at identified cryptic sites:

1. Target chain sequence is evaluated by ESM-1v.
2. Log-probabilities are computed for all 20 standard amino acids at each position:
   $$\text{Score} = \log P(\text{Mutant}) - \log P(\text{WT})$$
3. Alternative substitutions within the allowed set (`MUTATION_SET`, default `charged_polar`) are ranked. The highest-scoring mutation is selected.
4. If a wild-type residue at a predicted cryptic position is already charged or polar, it is skipped and the next ranked cryptic position is evaluated instead.
5. All scores and rankings are exported to `<PDB>_esm_summary.csv`.

---

## Model Weights

The weights archive on Zenodo (Quick Start step 2) contains:

| Weight | Size | Source |
|---|---|---|
| `esm1v_t33_650M_UR90S_1.pt` | 7.3 GB | Meta AI / Facebook Research |
| `prot_t5_xl_uniref50_full_v2/` | 6.8 GB | RostLab / ThorbenF (Hugging Face) |
| `sam2_weights/` | 1.0 GB | `giacomo-janson/sam2` |

The BioEmu2 image uses `bioemu2_weights/` (2.0 GB, `microsoft/bioemu2` on
Hugging Face) in place of `sam2_weights/`. It is not in the Zenodo archive;
`bash download_weights.sh --bioemu` fetches and verifies it.

Alternatively, download them from the original sources:

```bash
bash download_weights.sh
```

Each file is verified against the SHA-256 checksums in `SHA256SUMS`. A download
is written to a `.part` name and only moved into place once its hash matches, so
the partial file an interrupted transfer leaves behind is never mistaken for a
complete one on a later run. A file already on disk is re-verified rather than
trusted, and re-fetched if it does not match. A download whose hash is wrong is
discarded, not installed, and an existing good copy is left alone. Each file is
attempted up to three times.

The checksums are of the weights this project's published image was built from.
They detect truncation and corruption in transit; they are not signatures from
the upstream providers, whose sources are listed in `download_weights.sh` and
`THIRD_PARTY.md`.

---

## Notes on File Permissions & Licences

1. **Executable bit:** If files are transferred via cloud storage (e.g., OneDrive or Google Drive), the executable bit may be stripped. Re-enable it with:
   ```bash
   chmod +x launch_pipeline_local.sh download_weights.sh
   ```
2. **Licences:** Every component in the image is redistributable, so no licence key or registration is required. See [THIRD_PARTY.md](THIRD_PARTY.md) for the licence of each component.

---

## Citation

If you use CryptiScan, please cite:

> [Manuscript citation, to be added]

Archive (image, launcher and weights): Routh, R., Singh, N. K. & Radhakrishna, M.
*CryptiScan: container image and model weights*. Zenodo (2026).
https://doi.org/10.5281/zenodo.23527537
