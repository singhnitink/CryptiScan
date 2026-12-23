# Third-party components

The MIT license in `LICENSE` covers the CryptiScan scripts in this repository
only. The container image built from `pipeline_local.def`, and the archived
image deposited with the release, redistribute the components below under
their own licenses. Their notices are retained inside the image.

| Component | Version | License | Source |
|---|---|---|---|
| aSAM / SAM2 | commit `ce076ed` | Apache 2.0 | https://github.com/giacomo-janson/sam2 |
| fpocket | conda-forge build, pinned in the image | MIT | https://github.com/Discngine/fpocket |
| ESM-1v (`fair-esm`) | 2.0.0, `esm1v_t33_650M_UR90S_1` | MIT | https://github.com/facebookresearch/esm |
| ProtT5-XL-UniRef50 + CryptoBank head | `prot_t5_xl_uniref50_full_v2` | see upstream | https://huggingface.co/ThorbenF/prot_t5_xl_uniref50_full_v2 |
| MDAnalysis | 2.7.0 | GPL-2.0-or-later | https://www.mdanalysis.org |
| MDTraj | 1.10.3 | LGPL-2.1 | https://www.mdtraj.org |
| PyTorch | 2.4.0+cu124 | BSD-3-Clause | https://pytorch.org |
| NumPy, SciPy, pandas, Matplotlib | pinned in the image | BSD-3-Clause / PSF | respective projects |
| OpenMM | conda-forge build, recorded in the image | MIT; CUDA and OpenCL platforms LGPL | https://openmm.org |
| PDBFixer | conda-forge build, recorded in the image | MIT | https://github.com/openmm/pdbfixer |

The exact OpenMM and PDBFixer builds are written to
`/opt/pipeline/MUTATE_VERSION.txt` inside the image.

## The BioEmu2 image

The image built from `pipeline_local_bioemu.def` holds everything above except
aSAM / SAM2, and adds the components below, in an environment of their own
(`/opt/conda/envs/bioemu`). The exact versions are written to
`/opt/pipeline/BIOEMU2_VERSION.txt` and `/opt/pipeline/ENVIRONMENT.txt` inside
the image.

| Component | Version | License | Source |
|---|---|---|---|
| BioEmu2 (code) | commit `c87387a` | MIT; bundles third-party code and reference data under MIT, BSD, LGPL-3.0 and other notices, listed in its `NOTICES.md` | https://github.com/microsoft/bioemu2 |
| BioEmu2 checkpoint | `bioemu2-preview` | MIT | https://huggingface.co/microsoft/bioemu2 |
| PyTorch | 2.13.0 (CUDA 13) | BSD-3-Clause and others | https://pytorch.org |
| cuEquivariance (`cuequivariance`, `cuequivariance-torch`) | 0.11.1 | Apache-2.0 | https://github.com/NVIDIA/cuEquivariance |
| cuEquivariance kernels (`cuequivariance-ops-cu13`, `cuequivariance-ops-torch-cu13`) | 0.11.1 | **NVIDIA proprietary** ("License Agreement for NVIDIA Math Libraries Software Development Kits") | PyPI |
| Triton | 3.7.1 | MIT | https://github.com/triton-lang/triton |
| MDTraj | 1.11.1 | LGPL-2.1 | https://www.mdtraj.org |
| NVIDIA CUDA 13 runtime libraries (`nvidia-*` wheels) | pinned in the image | NVIDIA proprietary | PyPI |

**Before redistributing a built BioEmu2 image, read the NVIDIA agreement.**
BioEmu2's published checkpoint needs the cuEquivariance kernels to run, and
those are not open-source software. The definition file does not contain
them: it downloads them from PyPI when an image is built, so building an
image for your own use is one thing and publishing the result is another.
The license text is inside the image, under
`/opt/conda/envs/bioemu/lib/python3.12/site-packages/cuequivariance_ops_cu13-*.dist-info/licenses/`.
Nothing here is legal advice. The statement elsewhere in this repository that
every component of the image is redistributable was written about the aSAM
image and has not been established for this one.

## Mutagenesis

The mutagenesis step (`openmm_mutate.py`) uses PDBFixer and OpenMM, both MIT
licensed and shipped inside the image. Neither this repository nor the image
contains MODELLER or any code that calls it, and no license key is required.
`openmm.app.Modeller`, which `openmm_mutate.py` uses to edit the topology, is a
class of the OpenMM package and is unrelated to the MODELLER program.

## MDAnalysis and the GPL

`clean_structure.py` imports MDAnalysis, which is GPL-2.0-or-later. Scientific
Python tools that import MDAnalysis are commonly released under permissive
licenses, and that is the practice followed here. Anyone redistributing a
modified version of this repository in a context where GPL compatibility is
material should take their own legal advice.
