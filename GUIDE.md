# LigandSeek user guide

This guide walks through a complete LigandSeek run on your own cryo-EM map using **9BJJ** (EMDB entry [EMD-44634](https://www.ebi.ac.uk/emdb/EMD-44634), NVL bound to ATP and the inhibitor MM017) as a concrete example: organizing raw inputs, preparing the sample (including CryoAtom2 receptor reconstruction and SMI-TED ligand embeddings), running end-to-end prediction, inspecting outputs, and optional visualization.

Before starting, [install and load LigandSeek](README.md#install) (`source "$HOME/.local/ligandseek/environment.sh"`). On a cluster, run `prepare`, `infer`, and `run` on a GPU compute node.

## Arrange your input

Create a task directory anywhere writable (for example `My_tasks/task_1/` under the LigandSeek repository root) with the following layout:

```text
.../My_tasks/task_1/
├── raw/                     # Raw inputs you download and configure
│   ├── raw.json             # Input manifest (see below)
│   ├── emd_44634.map.gz     # Experimental cryo-EM density map
│   ├── protein.fasta        # (optional) Protein sequence(s) for CryoAtom2
│   ├── dna.fasta            # (optional) DNA sequence(s) for CryoAtom2
│   ├── rna.fasta            # (optional) RNA sequence(s) for CryoAtom2
│   └── receptor.cif         # (optional) Existing aligned receptor; mutually exclusive with CryoAtom2 (not used here)
├── reference/               # (optional) Deposited structure for visualization comparison only
│   └── reference.cif
├── prepared/                # Created by `ligandseek prepare` (contains sample.json)
└── predictions/             # Created by `ligandseek infer` (contains run.json and stage outputs)
```

`...` denotes the LigandSeek repository root, and `.../My_tasks/task_1` can be replaced with any working directory path. Keep the output directory names `prepared/` and `predictions/` if you plan to use the visualization script later; using other names may cause visualization to fail.

### Download the 9BJJ example files

Download the files below manually and place them into `raw/` (and optionally `reference/`):

- **Experimental density map (`raw/emd_44634.map.gz`)**: download [emd_44634.map.gz](https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-44634/map/emd_44634.map.gz) from [EMDB entry EMD-44634](https://www.ebi.ac.uk/emdb/EMD-44634).
- **Protein sequence (`raw/protein.fasta`)**: download the [9BJJ FASTA](https://www.rcsb.org/fasta/entry/9BJJ) from [RCSB PDB entry 9BJJ](https://www.rcsb.org/structure/9BJJ) and save it as `raw/protein.fasta`. 9BJJ contains no nucleic acids, so `dna.fasta` and `rna.fasta` are omitted.
- **Optional reference structure (`reference/reference.cif`)**: download [9BJJ.cif](https://files.rcsb.org/download/9BJJ.cif) from [RCSB PDB entry 9BJJ](https://www.rcsb.org/structure/9BJJ) and save it as `reference/reference.cif`. The reference structure is used only for optional ChimeraX visualization and never during inference.

### Write `raw/raw.json`

Save the following manifest as `raw/raw.json` (for your own map, adjust `sample_id`, file names, `resolution`, and `smiles`):

```json
{
  "sample_id": "9bjj",
  "experimental_map": "emd_44634.map.gz",
  "protein_fasta": "protein.fasta",
  "resolution": 3.06,
  "smiles": [
    "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O",
    "COCCN1c2ccc(cc2Sc3ccccc3C1=O)NC(=O)c4ccoc4",
    "[Mg+2]"
  ]
}
```

The three `smiles` entries are 9BJJ's candidate ligands: **ATP**, **A1AP0** (inhibitor MM017), and **Mg²⁺** (`[Mg+2]`). Under the default `--scope wide` setting, Match scores all candidates while Build docks small molecules and skips ions such as `[Mg+2]`.

Paths inside `raw.json` are resolved relative to `raw.json`. Choose one of three receptor modes:

- **CryoAtom2 with sequences (used above)**: omit `receptor_cif` and supply any of `protein_fasta`, `rna_fasta`, or `dna_fasta`.
- **CryoAtom2 sequence-free**: omit `receptor_cif` and all `*_fasta` fields.
- **Existing receptor**: supply `"receptor_cif": "receptor.cif"` aligned to the experimental map (takes precedence over FASTA files). 

Set `"receptor_source": "ca2"` if the structure was previously built by CryoAtom2; otherwise omit it to use the default `"deposited"`. `resolution` (in Å) is used to simulate receptor density on the experimental grid. If omitted, LigandSeek checks optional metadata or MRC header labels and defaults to `3.0`.

## Run LigandSeek end-to-end

Move into your task directory first:

```bash
cd My_tasks/task_1
```

On a shared machine, add `--cpu 8` to each command to use up to 8 logical CPUs. For example, run `ligandseek run raw/raw.json --k 11 --output . --cpu 8`. You can also set `export LIGANDSEEK_CPU=8` once for the shell and later run `unset LIGANDSEEK_CPU`. See [CPU limits](ADVANCED_GUIDE.md#cpu-limits).

### One line running (but not recommended)

To run **preparation and end-to-end inference in a single command**, use `ligandseek run`:

```bash
ligandseek run raw/raw.json --k 11 --output .
```

This single command writes `prepared/` and `predictions/` inside the target directory (`.`) and is **equivalent to running the two commands below** 
( `prepare`: ligandseek prepare raw/raw.json --output prepared, 
  followed by `infer`: ligandseek infer prepared/sample.json --k 11 --output predictions).

But running the two-lines version is recommended. Because you can reuse `prepared/sample.json` across multiple inference runs without repeating CryoAtom2 reconstruction and SMI-TED encoding.

### Prepare a new sample

```bash
ligandseek prepare raw/raw.json --output prepared
```

`prepare` builds a self-contained, portable `prepared/` directory:

- Reconstructs the receptor with CryoAtom2 (or copies your supplied `receptor_cif`) to `prepared/receptor.cif`.
- Resamples the experimental density and simulates receptor density on the same canonical 1 Å grid (`exp.npy`, `sim.npy`, `exp.npz`, `sim.npz`).
- Encodes each candidate SMILES with IBM SMI-TED (`smi_ted_289m/<sample_id>/candidate_<i>.npz`).
- Writes `prepared/sample.json` (with paths relative to itself) and `prepared/prepare.json` (provenance).

Common options: `<raw.json>` (required input manifest), `--output <dir>` (required; must not already exist), and `--models <dir>` (optional; defaults to `LIGANDSEEK_MODELS` set by `environment.sh`). See [Prepare/INPUTS.md](Prepare/INPUTS.md) for prepared file formats and [the advanced guide](ADVANCED_GUIDE.md) for all commands and parameters.

### Run end-to-end inference

```bash
ligandseek infer prepared/sample.json --k 11 --output predictions
```

- `infer` runs the full three-stage pipeline on `prepared/sample.json` — **Find** (locate candidate ligand regions), **Match** (score candidate identities and foreground probability), **Plan** (select docking requests), and **Build** (generate ranked 3D poses) — and writes all outputs to `predictions/`.

- Choose `--output` carefully. If the directory specified by `--output` already contains a `run.json` file, LigandSeek deletes and recreates that entire directory before running. Keep `raw/`, `reference/`, and `prepared/` outside `--output`.

- Common inference options include `--k` (maximum number of docking requests), `--scope` (`wide`, `narrow`, or `all`), `--until` (`find`, `match`, or `build`), and `--find-seed` / `--match-seed` / `--build-seed`. See [the advanced guide](ADVANCED_GUIDE.md#cli-options-reference) for the full CLI reference.

## Inspect predictions

| Path under `predictions/` | Contents |
| --- | --- |
| `run.json` | The resolved sample, command options, and model directory. |
| `find.json` | Candidate regions and their centers in map-world XYZ coordinates in ångströms. |
| `match.json` | Foreground probabilities and candidate identity scores for those regions. Score arrays follow `identity_smiles`. |
| `plan.json` | Proposed docking requests and chosen SMILES, indexed by Find's `blob_id`. |
| `build.json` | Submitted docking requests with status, pose paths relative to its `build/` subdirectory, and the selected original sample indices. |
| `build/<blob_id>/poses.sdf` | Poses for a successful request. Read the indexed path in `build.json`. |
| `build/<blob_id>/ranking.json` | Per-pose metrics and the selected pose index. |

See [Infer/README.md](Infer/README.md) for detailed file and field contracts.

## Optional visualization

From the LigandSeek repository root, export a portable ChimeraX session (with embedded maps) for your task directory:

```bash
bash visualization/visualize.sh My_tasks/task_1
```

This creates `My_tasks/task_1/visualization.cxs` and `My_tasks/task_1/visualization/`. The script expects either `prepared/` + `predictions/` (as created above) or `input/` + `output/` (used by pre-packaged examples in `Big_Instance/`); using other directory names may cause visualization to fail. If you re-run visualization on the same directory, remove or move existing `visualization/` and `visualization.cxs` first.

See [visualization/README.md](visualization/README.md) for ChimeraX installation, `--materials-only` export, and exploring the session.

## Advanced usage modes

Beyond the standard end-to-end mode, LigandSeek supports staged and human-in-the-loop workflows:

- **Find-only**: detect candidate ligand-binding regions without identity matching or docking (`--until find`).
- **Find + Build**: locate candidate regions with Find, inspect them in ChimeraX, and manually assign SMILES to chosen regions for docking.
- **Semi-automated Find + Match → Review/Plan → Build**: stop after Match (`--until match`), inspect blobs in ChimeraX and preview the automatic docking plan with `plan`, optionally override ligand identities, skip regions, or fix seeds via `decisions.json`, and then run `build` for docking.

See [the advanced usage guide](ADVANCED_GUIDE.md) for complete walkthroughs, `decisions.json` examples, and the full CLI parameter reference.
