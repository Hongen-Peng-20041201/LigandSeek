# Infer inputs, stage outputs, and field contracts

This document specifies the prepared input manifest (`sample.json`), stage summary JSON files, and manual override format (`decisions.json`) used by `ligandseek infer`, `plan`, and `build`.

For step-by-step usage, see the [user guide](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/GUIDE.md) and the [advanced usage guide](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/ADVANCED_GUIDE.md). For shared model weights and libraries under `--models`, see [MODELS.md](MODELS.md).

## Prepared sample (`sample.json`)

`sample.json` describes a single prepared sample. All file paths inside it are resolved relative to the directory containing `sample.json`.

| Field | Description |
| --- | --- |
| `sample_id` | Sample identifier (for example `"9bjj"`). |
| `experimental_map` | Path to the experimental density grid (`exp.npy` + `exp.npz`, or legacy `.mrc`/`.map.gz`). |
| `simulated_map` | Path to the simulated receptor density on the same grid (`sim.npy` + `sim.npz`). |
| `receptor_cif` | Path to the receptor structure in mmCIF format in the map's world XYZ coordinates (Å). |
| `receptor_source` | Calibration selector: `"ca2"` (CryoAtom2-reconstructed receptor) or `"deposited"`. |
| `map_convention` | Optional map origin convention (`"mrc"` default, or `"adaligand"` for legacy prepared archives). |
| `identities` | Ordered list of candidate ligand records, each containing `smiles`, optional `embedding` (path to `.npz`/`.npy` or `null`), and optional `ccd_id` / `type_tag`. |

During inference, SMILES strings across `sample.json`, `--candidates`, `--decisions`, and `--reference` are canonicalized with RDKit (omitting stereochemistry and isotopes). Duplicate canonical SMILES in `identities` are merged in first-appearance order to form the sample's `identity_smiles` axis.

## Stage summary files

All stage outputs share `sample_id`, `identity_smiles`, and Find's integer `blob_id`.

| Output file | Key fields and semantics |
| --- | --- |
| `run.json` | Records `sample` (resolved input paths and normalized identities), `command` (subcommand, stage options, and paths), and `identity_inputs` (mapping from original input SMILES to canonical SMILES). If `<output>/run.json` exists, rerunning deletes and recreates `<output>`. |
| `find.json` | Top-level `sample_id`, `identity_smiles`, `seed`, and `candidates`. Each candidate records `blob_id`, `centered_box_index`, `center_xyz_A` (mean voxel center in map-world XYZ Å, e.g. `[12.5, -3.0, 8.25]`), `selected` (Find Gaussian selection flag), and `probability_mean`. |
| `match.json` | Preserves Find's `candidates` and adds `identity_scores` (aligned to top-level `identity_smiles`; `null` when an identity could not be encoded), `foreground_probability`, and `predicted_smiles` (highest-scoring available SMILES; ties break by earlier index in `identity_smiles`). |
| `plan.json` | Top-level `scope`, `k`, `seed`, `foreground_threshold`, and all `candidates` ordered by `inspection_rank` (`selected=true` regions first, then descending `probability_mean` and ascending `blob_id`). Adds `probability_rank`, `inspection_rank`, `planned_docking_rank` (1-based or `null`), `predicted_smiles`, `manual_input_smiles`, `chosen_smiles`, `selection_source` (`"automatic"` or `"manual"`), `plan_action` (`"dock"` or `"skip"`), `reason` (`"eligible"`, `"manual_dock"`, `"manual_skip"`, `"no_identity"`, `"below_foreground_threshold"`, `"known_non_small_molecule"`, `"budget_exhausted"`, or `"reference_failed_*"`), `engine` (`"dg"` or `null`), and `sampling_seed`. |
| `build.json` | Top-level `sample_id`, `identity_smiles`, and `results` (submitted docking requests in `docking_rank` order). Each result records `blob_id`, `docking_rank`, `status` (`"success"`, `"partial"`, or `"failed"`), `pose_file` (relative to `build/`, e.g. `"8/poses.sdf"`, or `null` if failed), and `top1_sample_index` (original sample index, whereas `sdf_index` in `ranking.json` indexes physical records inside `poses.sdf`). |

## Manual overrides (`decisions.json`)

A `--decisions` file is a JSON array of per-region objects addressed by `blob_id` from `find.json` or `match.json`:

```json
[
  {
    "blob_id": 8,
    "action": "dock",
    "smiles": "COCCN1c2ccc(cc2Sc3ccccc3C1=O)NC(=O)c4ccoc4",
    "seed": 123
  },
  {
    "blob_id": 10,
    "action": "skip"
  }
]
```

- `blob_id`: required integer region identifier.
- `action`: `"auto"` (default), `"dock"`, or `"skip"`.
- `smiles`: optional SMILES override; accepts either a candidate in `sample.json` or an arbitrary valid SMILES (canonicalized before docking).
- `seed`: optional integer seed overriding `(build_seed + blob_id) mod 2^32`.

## Stage internals and Python entry points

The CLI delegates to `run_sample` in [ligandseek/pipeline.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/pipeline.py), which executes each stage through [ligandseek/runtime.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/runtime.py) and computes docking plans via [ligandseek/selection.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/selection.py).

For stage-specific intermediate files under `find/`, `match/`, and `build/`, see:

- [Find outputs](ligandseek/find/README.md) (`probability_map.npz`, `F2_blobs.npz`, `F2_centered.npz`)
- [Match outputs](ligandseek/match/README.md) (`match_model.json`, `match/chemistry/`)
- [Build outputs](ligandseek/build/README.md) (`scientific_input.json`, `candidates.json`, `poses.sdf`, `confidence.npz`, `ranking.json`)
