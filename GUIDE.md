# LigandSeek user guide

This guide uses **9BJJ** ([EMD-44634](https://www.ebi.ac.uk/emdb/EMD-44634)) to show how to start from a cryo-EM map and candidate SMILES. For the prepared example and its original predictions, see [Big_Instance](Big_Instance/README.md).

Before starting, [install and load LigandSeek](README.md#install) (`source "$HOME/.local/ligandseek/environment.sh"`). On a cluster, run `prepare`, `infer`, and `run` on a GPU compute node.

## Arrange your input

Start with a new task directory under the LigandSeek repository root. Add the following files by hand. LigandSeek creates `prepared/` and `predictions/` later.

```text
My_tasks/task_1/
├── raw/
│   ├── raw.json
│   ├── emd_44634.map.gz
│   └── protein.fasta
└── reference/                # Optional, for visualization only
    └── reference.cif
```

### Download the 9BJJ example files

For the exact archived inputs, download [9bjj.tar.gz](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/v1.1.0/9bjj.tar.gz) and copy only `raw/` and optionally `reference/` into the new task directory. The archive already contains the manifest shown below.

You can also download the files individually and save them under the following names.

| Download | Save as |
| --- | --- |
| [Experimental map from EMDB](https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-44634/map/emd_44634.map.gz) | `raw/emd_44634.map.gz` |
| [Protein sequences from RCSB PDB](https://www.rcsb.org/fasta/entry/9BJJ) | `raw/protein.fasta` |
| [Optional reference structure from RCSB PDB](https://files.rcsb.org/download/9BJJ.cif) | `reference/reference.cif` |

The RCSB FASTA download can differ from the archived file in header text and sequence order.

### Write `raw/raw.json`

If you downloaded the files individually, save this manifest as `raw/raw.json`.

```json
{
  "sample_id": "9bjj",
  "experimental_map": "emd_44634.map.gz",
  "protein_fasta": "protein.fasta",
  "map_convention": "adaligand",
  "resolution": 3.06,
  "smiles": [
    "[H]OC1([H])C([H])(n2c([H])nc3c(N([H])[H])nc([H])nc32)OC([H])(C([H])([H])OP(=O)(O[H])OP(=O)(O[H])OP(=O)(O[H])O[H])C1([H])O[H]",
    "[H]c1oc([H])c(C(=O)N([H])c2c([H])c([H])c3c(c2[H])Sc2c([H])c([H])c([H])c([H])c2C(=O)N3C([H])([H])C([H])([H])OC([H])([H])[H])c1[H]",
    "[Mg+2]"
  ]
}
```

The candidate order is **ATP**, **A1AP0** (inhibitor MM017) and **Mg²⁺**. The default `wide` scope scores all three and excludes ions from automatic docking.

This manifest was reconstructed from the original 9BJJ inputs. Keep `"map_convention": "adaligand"` and the 3.06 Å resolution for this example. For your own data, change the sample ID, file names, resolution and SMILES. The default is `adaligand`. Set `"map_convention": "mrc"` for the alternative map origin.

Paths in `raw.json` are relative to that file. Choose one receptor mode.

- **CryoAtom2 with sequences** (used above). Supply any of `protein_fasta`, `rna_fasta` or `dna_fasta`.
- **CryoAtom2 without sequences**. Omit all `*_fasta` fields and `receptor_cif`.
- **Existing receptor**. Supply `"receptor_cif": "receptor.cif"` aligned to the map. This takes precedence over any FASTA files. Set `"receptor_source": "ca2"` if CryoAtom2 built it. Otherwise the default is `"deposited"`.

The `resolution` value in Å is used to simulate receptor density. If omitted, LigandSeek checks metadata or MRC header labels and falls back to 3.0 Å.

## Run LigandSeek end-to-end

From the repository root, enter your task directory. Choose either the two steps below or the [single command](#one-command-alternative).

```bash
cd My_tasks/task_1
```

**Validation status.** The revised 9BJJ walkthrough still needs a full GPU run with the reconstructed manifest. The historical run started from prepared inputs. A fresh preparation may give different results.

### Prepare a new sample

```bash
ligandseek prepare raw/raw.json --output prepared
```

The `prepared/` directory must not already exist. This step reconstructs the receptor with CryoAtom2 or copies the supplied receptor, aligns experimental and simulated density on a 1 Å grid, and encodes candidate SMILES with IBM SMI-TED. It writes `prepared/sample.json` for inference and `prepared/prepare.json` for provenance. See [prepared file formats](Prepare/INPUTS.md).

### Run end-to-end inference

```bash
ligandseek infer prepared/sample.json --k 11 --output predictions
```

Find locates regions, Match scores candidate identities, and the docking plan selects up to 11 requests for Build to generate ranked poses. Reuse `prepared/sample.json` to repeat inference without repeating preparation.

**The output directory must be new.** If `predictions/` already exists, move it aside or use a new name such as `--output predictions-2`. To rerun the historical 9BJJ example with the original prepared inputs and Build seed `43200000`, use [its supplied script](Big_Instance/README.md#rerunning-an-example), which deletes the example’s previous `predictions/`. The tutorial uses the default Build seed `0`.

### One-command alternative

In a fresh task directory with the same `raw/` files, use this command to run both steps with the same options. It creates `prepared/` and `predictions/` in the current directory.

```bash
ligandseek run raw/raw.json --k 11 --output .
```

On a shared machine, add `--cpu 8` to each command or set `export LIGANDSEEK_CPU=8` for your shell. See [CPU limits](ADVANCED_GUIDE.md#cpu-limits).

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

From `My_tasks/task_1/`, export a portable folder.

```bash
bash ../../visualization/visualize.sh .
```

Copy the entire `visualization/` folder to your computer. In a fresh ChimeraX window, choose **File → Open** and select `visualization/open.py`. Move any previous `visualization/` folder aside before exporting again. See [visualization and ligand identities](visualization/README.md).

## Advanced usage modes

The [advanced guide](ADVANCED_GUIDE.md) covers Find alone, Find followed by manual docking, and a staged workflow for reviewing Match assignments and the plan before Build. It also lists all CLI options and shows how to override decisions.
