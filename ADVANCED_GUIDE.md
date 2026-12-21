# LigandSeek advanced usage guide

**New to LigandSeek?** The [user guide](GUIDE.md) covers preparing a sample and running the standard end-to-end pipeline. Use this guide for staged workflows (**Find-only**, **Find + Build**, and **semi-automated Find + Match → Plan → Build**), manual overrides (`decisions.json`), and the full CLI reference.

All examples below assume you already prepared `My_tasks/task_1/prepared/sample.json` following [GUIDE.md](GUIDE.md#prepare-a-new-sample) and loaded `environment.sh`.

## Subcommands

| Command | Reads | Stops after | Typical use |
| --- | --- | --- | --- |
| `prepare` | Raw manifest (`raw.json`) | Sample preparation (`prepared/`) | Reconstruct receptor (optional CryoAtom2), align grids, encode SMILES, and write reusable `prepared/sample.json`. |
| `run` | Raw manifest (`raw.json`) | `prepare` + `infer` (respects `--until`) | One-command end-to-end run writing `prepared/` and `predictions/` under `--output`. |
| `infer` | Prepared `sample.json` | `--until` (`find`, `match`, or default `build`) | Run from a prepared sample; stop early at `find` or `match` for inspection. |
| `plan` | Prepared `sample.json` + saved `find.json` or `match.json` | Docking plan (`plan.json`, no docking) | Preview automatic docking requests or test `decisions.json` on CPU before running Build. |
| `build` | Prepared `sample.json` + saved `find.json` or `match.json` | Docking poses (`build.json` and `build/`) | Skip Find and Match and run docking directly from saved regions, optionally guided by `decisions.json`. |

## Directory convention for staged runs

Keep your task directory clean with the same core folders from [GUIDE.md](GUIDE.md) (`raw/`, `reference/`, `prepared/`, `predictions/`), plus at most **one** archived folder (`saved/`) when splitting Find/Match and Build into separate steps:

```text
My_tasks/task_1/
├── raw/              # Original inputs (never modified)
├── reference/        # (optional) Deposited structure for visualization
├── prepared/         # Output of `ligandseek prepare` (contains sample.json)
├── predictions/      # Active prediction directory used by `visualize.sh`
├── saved/            # (staged runs only) Archived Find or Find+Match output for `build` to read
└── decisions.json    # (optional) User-written manual overrides (keep outside `predictions/`)
```

Three rules to keep in mind:

- **Keep `prepared/` + `predictions/` for visualization.** `visualization/visualize.sh` expects `prepared/` + `predictions/` (or `input/` + `output/` in `Big_Instance/`); using other names for the active prediction folder may cause visualization to fail. Before running `visualize.sh` again on the same task directory, delete or move the previous `visualization/` folder and `visualization.cxs` file.
- **Keep `saved/` clean between workflows.** If `saved/` already exists from a previous run, move or remove it before running `mv predictions saved` (otherwise `mv` places `predictions/` inside `saved/`).
- **Place `decisions.json` at `My_tasks/task_1/decisions.json` (never inside `predictions/`).** Whenever `--output` already contains a `run.json`, LigandSeek deletes and recreates that directory before running.

---

## 1. Find-only mode

Use `--until find` when you only want candidate ligand-binding regions without identity matching or docking. No extra directories are needed.

If you do not need Match at all, you may set `"smiles": []` in `raw/raw.json` during `prepare` to skip SMI-TED encoding.

```bash
cd My_tasks/task_1
ligandseek infer prepared/sample.json --until find --output predictions
bash ../../visualization/visualize.sh .
```

- Inspect `predictions/find.json` for region IDs (`blob_id`), centers (`center_xyz_A`), and scores.
- Open `My_tasks/task_1/visualization.cxs` in ChimeraX and expand **Find blobs** in the **Models** panel (`Find blobs` are hidden by default when opened).

---

## 2. Find + Build mode (skip Match)

Use this mode when you already know which ligand belongs in each binding site after inspecting Find regions and want to skip Match completely.

Because `find.json` has no `predicted_smiles`, running `build` directly on `find.json` without `--decisions` skips every region (`reason: "no_identity"`). You must provide `decisions.json` mapping each target `blob_id` to its SMILES.

### Step 1: Run Find and inspect blobs

```bash
cd My_tasks/task_1
ligandseek infer prepared/sample.json --until find --output predictions
bash ../../visualization/visualize.sh .
```

Open `My_tasks/task_1/visualization.cxs` in ChimeraX, expand **Find blobs**, and note the `Blob <id>` numbers you want to dock.

### Step 2: Create `My_tasks/task_1/decisions.json`

Save the file at **`My_tasks/task_1/decisions.json`** (directly in the task directory, alongside `prepared/` and `predictions/`). Example for 9BJJ docking ATP at region 0 and A1AP0 at region 8:

```json
[
  {
    "blob_id": 0,
    "action": "dock",
    "smiles": "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O",
    "seed": 0
  },
  {
    "blob_id": 8,
    "action": "dock",
    "smiles": "COCCN1c2ccc(cc2Sc3ccccc3C1=O)NC(=O)c4ccoc4",
    "seed": 8
  }
]
```

### Step 3: Run Build and visualize both blobs and poses

Move the Find output to `saved/`, run `build` into `predictions/`, copy `saved/find` and `saved/find.json` into `predictions/` so ChimeraX displays **both Find blobs and docked poses**, clear the previous visualization, and re-export:

```bash
mv predictions saved
ligandseek build prepared/sample.json --candidates saved/find.json --decisions decisions.json --output predictions
cp -r saved/find saved/find.json predictions/
rm -rf visualization visualization.cxs
bash ../../visualization/visualize.sh .
```

To iterate on `decisions.json` later, edit `My_tasks/task_1/decisions.json` and rerun the last four lines (keep `saved/` intact).

---

## 3. Semi-automated workflow (Find + Match → Review/Plan → Build)

Use this three-step workflow when you want Match to propose ligand identities first, review the blobs and docking plan yourself, optionally adjust individual assignments in `decisions.json`, and then run docking.

### Step 1: Run Find + Match (stop before docking) and visualize

```bash
cd My_tasks/task_1
ligandseek infer prepared/sample.json --until match --output predictions
bash ../../visualization/visualize.sh .
```

Open `My_tasks/task_1/visualization.cxs` in ChimeraX and expand **Find blobs** to inspect each `Blob <id>` in 3D. Check `predictions/match.json` to see each region's `foreground_probability`, `identity_scores`, and `predicted_smiles`.

### Step 2: Review the automatic plan and optionally write `decisions.json`

Run `plan` (fast, CPU-only) to inspect the mechanical docking plan before spending GPU time on Build:

```bash
ligandseek plan prepared/sample.json --candidates predictions/match.json --k 11 --output plan
```

Open `plan/plan.json` to check each region's `inspection_rank`, `planned_docking_rank`, `chosen_smiles`, `plan_action` (`dock` or `skip`), and `reason`.

If you want to override specific regions, create **`My_tasks/task_1/decisions.json`** (directly in the task directory). Example for 9BJJ forcing A1AP0 with seed `123` at `blob_id` 8, skipping `blob_id` 10, and keeping automatic selection on `blob_id` 0 while pinning its seed to `456`:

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
  },
  {
    "blob_id": 0,
    "action": "auto",
    "seed": 456
  }
]
```

Field rules for `decisions.json`:

- `blob_id` (required): integer region identifier from `find.json` or `match.json` (matches `Blob <id>` in ChimeraX).
- `action` (optional, default `"auto"`): `"dock"` (dock with `smiles`, or `predicted_smiles` if `smiles` is omitted; counts toward `--k`), `"skip"` (exclude region), or `"auto"` (keep automatic filtering/identity; useful for overriding only `seed`).
- `smiles` (optional): any SMILES from `sample.json`, or a new SMILES not listed in `sample.json` (canonicalized automatically before docking).
- `seed` (optional): integer seed overriding the default `(build_seed + blob_id) mod 2^32`.

You can preview the overridden plan in place:

```bash
ligandseek plan prepared/sample.json --candidates predictions/match.json --decisions decisions.json --k 11 --output plan
```

After reviewing `plan/plan.json`, you can remove the `plan/` directory if you no longer need it (`rm -rf plan`).

### Step 3: Run Build and visualize both blobs and poses

Move the Match output to `saved/`, run `build` into `predictions/` (omit `--decisions decisions.json` if you did not create one), restore `find` and `find.json` into `predictions/` so the final ChimeraX session includes both Find blobs and predicted poses, clear the old visualization, and re-export:

```bash
mv predictions saved
ligandseek build prepared/sample.json --candidates saved/match.json --decisions decisions.json --k 11 --output predictions
cp -r saved/find saved/find.json predictions/
rm -rf visualization visualization.cxs
bash ../../visualization/visualize.sh .
```

To adjust `My_tasks/task_1/decisions.json` and dock again without rerunning Find or Match, simply rerun the last four lines.

---

## CLI options reference

| Option | Commands | Default / behavior |
| --- | --- | --- |
| `sample` | All | Required positional argument: `raw.json` for `prepare`/`run`, or prepared `sample.json` for `infer`/`plan`/`build`. Relative paths inside the JSON are resolved relative to that JSON file. |
| `--cpu N` | All | Limit execution to N logical CPUs. Overrides `LIGANDSEEK_CPU`. See [CPU limits](#cpu-limits). |
| `--quiet` | All | Hide [progress updates](#progress-updates). Also available as `LIGANDSEEK_QUIET=1`. |
| `--output` | All | Required output directory (resolved relative to the current working directory). For `prepare`, the directory must not exist. For `run`, `<output>/prepared/` must not exist. For `infer`, `plan`, and `build`, if `<output>/run.json` already exists, the entire `<output>` directory is deleted and recreated. |
| `--models` | All | Path to the shared model assets directory. Defaults to `LIGANDSEEK_MODELS` from `environment.sh`. Optional for `plan`; when supplied to `plan`, unlabeled candidate SMILES are classified so `wide` filtering can identify small molecules. |
| `--candidates` | `plan`, `build` | Required path to `find.json` or `match.json` from the same sample. Stored scores are read using that file's `identity_smiles` and mapped onto the current sample's canonical identity order. |
| `--until` | `infer`, `run` | Last stage to execute: `find`, `match`, or `build` (default: `build`). |
| `--scope` | `infer`, `run`, `plan`, `build` | Automatic candidate filter (default: `wide`). `wide` docks candidates classified as `small_molecule` (or unknown type); `narrow` additionally applies ground-truth eligibility from `--reference` when available; `all` removes the small-molecule type filter. |
| `--k` | `infer`, `run`, `plan`, `build` | Non-negative integer cap on docking requests per sample. Omit for no limit; `0` ranks and evaluates candidates without submitting docking requests. |
| `--foreground-threshold` | `infer`, `run`, `plan`, `build` | Optional float in `[0, 1]`. Automatic requests below this Match foreground probability are skipped (`below_foreground_threshold`). Disabled by default; equal or unknown probabilities pass. |
| `--decisions` | `infer`, `run`, `plan`, `build` | Optional path to a JSON array of per-region overrides (`blob_id`, `action`, `smiles`, `seed`). |
| `--reference` | `infer`, `run`, `plan`, `build` | Optional ground-truth reference JSON used only when `--scope narrow` is set. |
| `--find-seed` | `infer`, `run` | Integer RNG seed for Find (default: `0`). |
| `--match-seed` | `infer`, `run` | Integer RNG seed for Match (default: `0`). |
| `--build-seed` | `infer`, `run`, `plan`, `build` | Base integer RNG seed for Build (default: `0`). Per-region seeds default to `(build_seed + blob_id) mod 2^32`; a `seed` in `decisions.json` takes precedence. |

### CPU limits

Use `--cpu 8` on any LigandSeek subcommand, or set `LIGANDSEEK_CPU=8` for a script such as `LIGANDSEEK_CPU=8 bash run.hsh`. If neither is set, LigandSeek leaves CPU affinity and thread settings unchanged.

Choose a positive integer within both the current Linux affinity mask (`taskset -pc $$`) and `SLURM_CPUS_PER_TASK` when set to a positive integer. LigandSeek selects the lowest allowed CPU IDs and prints them before starting. Invalid requests and binding failures stop the command before it changes any output. Request CPUs from your scheduler separately.

### Python entry points

The CLI delegates to two Python functions using snake_case equivalents of the CLI flags (for example, `foreground_threshold`, `build_seed`) and `pathlib.Path` paths:

- `ligandseek_prepare.prepare_sample(raw, models, output)` — returns the path to `prepared/sample.json`.
- `ligandseek.pipeline.run_sample(sample, output, *, command="infer", ...)` — writes the requested stage outputs and returns `None`.

## Related documentation

- [GUIDE.md](GUIDE.md) — End-to-end walkthrough on a new cryo-EM map.
- [Infer/README.md](Infer/README.md) — Detailed file and field contracts for `sample.json`, `find.json`, `match.json`, `plan.json`, `build.json`, and `decisions.json`.
- [Infer/MODELS.md](Infer/MODELS.md) — Layout of the shared `--models` asset directory.
- [Prepare/INPUTS.md](Prepare/INPUTS.md) — Prepared directory files and density grid coordinate convention.
- [Big_Instance/README.md](Big_Instance/README.md) — Pre-packaged benchmark examples and rerun notes.
- [visualization/README.md](visualization/README.md) — ChimeraX session export and viewer controls.
