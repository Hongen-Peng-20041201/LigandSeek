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
| `receptor_source` | Selects the calibration for `"ca2"` (a CryoAtom2 receptor) or `"deposited"`. |
| `map_convention` | Raw maps default to `"adaligand"`. Set `"mrc"` to treat a nonzero origin as the first sample point in Å. Saved NPY/NPZ grids retain their geometry. |
| `identities` | Ordered list of candidate ligand records, each containing `smiles`, optional `embedding` (path to `.npz`/`.npy` or `null`), and optional `ccd_id` / `type_tag`. |
| `smiles_inputs` | Optional list in the original input order. Each `input_smiles` preserves the user's text. The zero-based `identity_index` points into `identities` or is `null` if no identity exists. |

Match and Build use the exact prepared strings. Infer sorts the unique strings in ascending order and updates both the input indices and any existing Match scores. For example, `OCC` and `CCO` can point to the same `CCO` identity while retaining their original spelling. If `smiles_inputs` is missing, Infer looks for the same list in `prepare.json` beside `sample.json`.

## Stage summary files

**Choose a new output directory for each run.** `infer`, `plan` and `build` stop if `--output` already exists, even if it is empty or contains an interrupted run. The seven bundled `run.hsh` scripts explicitly clear their own `predictions/` before invoking the CLI.

The four prediction files share `sample_id` and the ordered `identity_smiles` list. Use Find's integer `blob_id` to connect a region across stages.

| Output file | Key fields and semantics |
| --- | --- |
| `run.json` | Records `sample` (resolved paths and sorted identities), `command` (options and paths), and `identity_inputs` (prepared strings before sorting). Both strings in each `identity_inputs` entry describe the prepared identity. Use `sample.smiles_inputs` for the original text. |
| `find.json` | Top-level `sample_id`, `identity_smiles`, `seed`, and `candidates`. Each candidate records `blob_id`, `centered_box_index`, `center_xyz_A` (mean voxel center in map-world XYZ Å, e.g. `[12.5, -3.0, 8.25]`), `selected` (Find Gaussian selection flag), and `probability_mean`. |
| `match.json` | Preserves Find's `candidates` and adds `identity_scores` (aligned to top-level `identity_smiles`; `null` when an identity could not be encoded), `foreground_probability`, and `predicted_smiles` (highest-scoring available SMILES; ties break by earlier index in `identity_smiles`). |
| `plan.json` | Top-level `scope`, `k`, `seed`, `foreground_threshold`, and all `candidates`. Independent sites come first. Blobs follow in order of `inspection_rank` (`selected=true` regions first, then descending `probability_mean` and ascending `blob_id`). Adds `probability_rank`, `inspection_rank`, `planned_docking_rank` (1-based or `null`), `predicted_smiles`, `manual_input_smiles`, `chosen_smiles`, `selection_source` (`"automatic"` or `"manual"`), `plan_action` (`"dock"` or `"skip"`), `reason` (`"eligible"`, `"manual_dock"`, `"manual_skip"`, `"no_identity"`, `"below_foreground_threshold"`, `"known_non_small_molecule"`, `"budget_exhausted"`, or `"reference_failed_*"`), `engine` (`"dg"` or `null`), and `sampling_seed`. |
| `build.json` | Top-level `sample_id`, `identity_smiles`, and `results` (submitted docking requests in `docking_rank` order). Each result records `blob_id` or `site_id`, `docking_rank`, `status` (`"success"`, `"partial"`, or `"failed"`), `pose_file` (relative to `build/`, e.g. `"8/poses.sdf"`, or `null` if failed), and `top1_sample_index` (original sample index, whereas `sdf_index` in `ranking.json` indexes physical records inside `poses.sdf`). |

## Dock at independent sites

Save a JSON list as `decisions.json`. Each independent site uses `center_xyz_A` in the original map frame (XYZ, Å) and `smiles`. Repeat a center to try another ligand. A seed in one entry overrides the default for that request.

```json
[
  {"center_xyz_A": [12.5, -3.0, 8.25], "smiles": "CCO"},
  {"center_xyz_A": [12.5, -3.0, 8.25], "smiles": "CCN", "seed": 7}
]
```

```bash
ligandseek plan prepared/sample.json --decisions decisions.json --output planned
ligandseek build prepared/sample.json --decisions decisions.json --output reviewed
```

Without `--candidates`, these commands process only independent sites. Add `--candidates predictions/match.json` or `--candidates predictions/find.json` to include regions. Keep the sample, decisions and candidates outside the output. To try another decision, choose a fresh output path such as `--output reviewed-2`.

Sites get consecutive IDs starting at 0 in file order. Their default seed is `(build_seed + site_id) mod 2^32`. Site 0 goes to `build/site_0/`, Blob 0 to `build/0/`. With `--k`, sites use the budget first. Remaining requests follow the original Blob order. Excess requests remain in the plan as `budget_exhausted`. The same rules apply to `run` and `infer`.

## Manual overrides (`decisions.json`)

A `--decisions` file contains one JSON array. Use each `blob_id` from `find.json` or `match.json` at most once. You may also add independent sites.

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

- `blob_id`: integer region identifier for a Blob decision. Omit this field for an independent site.
- `action`: `"auto"` (default), `"dock"`, or `"skip"`.
- `smiles`: optional SMILES override; accepts either a candidate in `sample.json` or an arbitrary valid SMILES (prepared once before docking).
- `seed`: optional integer seed overriding both the common seed and the derived seed.

## Sampling and ranking

Use `--seed 42` on `run`, `infer`, `plan` or `build` to set a common seed for every stage that runs and each planned Build request. A seed in `decisions.json` takes precedence for that request. Otherwise, without `--seed`, Build adds the Blob or Site ID to the Build seed modulo 2^32. CryoAtom2 uses its own defaults.

Build checks explicit stereochemistry during ranking. For a manual identity it uses the specified input string. For an automatic choice it checks the original strings linked to that identity. Reference coordinates never supply a stereo template. This check changes the score only after sampling.

`build/<blob_id>/ranking.json` records the supplied `input_smiles` and `stereo_source`. With `explicit`, a pose earns one point for matching the template. With `disabled` (`--no-stereo`), `unspecified`, `ambiguous` or `template_mismatch`, the scorer gives every otherwise scorable pose the same point. `no_pose` indicates that no pose file was produced.

## Reading the code

1. Start with `run_sample` in [pipeline.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/pipeline.py). [identity.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/identity.py) connects the input strings to the ordered scores. [runtime.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/runtime.py) runs each model in its own process.
2. Follow [Find](ligandseek/find/README.md) from the probability map to candidate centers, then [Match](ligandseek/match/README.md) from valid identity indices to per-region scores.
3. Read [selection.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Infer/ligandseek/selection.py) for request order and overrides, then [Build](ligandseek/build/README.md) for coordinates and rankings.
