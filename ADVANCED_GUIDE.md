# LigandSeek advanced usage guide

**New to LigandSeek?** The [user guide](GUIDE.md) covers preparing a sample and running the standard end-to-end pipeline. Use this guide for staged workflows (**Find-only**, **Find + Build**, and **semi-automated Find + Match → Plan → Build**), manual overrides (`decisions.json`), and the full CLI reference.

All examples below assume you already prepared `My_tasks/task_1/prepared/sample.json` following [GUIDE.md](GUIDE.md#prepare-a-new-sample) and loaded `environment.sh`.

## Subcommands

| Command | Reads | Stops after | Typical use |
| --- | --- | --- | --- |
| `prepare` | Raw manifest (`raw.json`) | Sample preparation (`prepared/`) | Reconstruct receptor (optional CryoAtom2), align grids, encode SMILES, and write reusable `prepared/sample.json`. |
| `run` | Raw manifest (`raw.json`) | `prepare` + `infer` (respects `--until`) | One-command end-to-end run writing `prepared/` and `predictions/` under `--output`. |
| `infer` | Prepared `sample.json` | `--until` (`find`, `match`, or default `build`) | Run from a prepared sample; stop early at `find` or `match` for inspection. |
| `plan` | Prepared `sample.json` + saved regions or independent sites | Docking plan (`plan.json`, no docking) | Preview automatic docking requests or test `decisions.json` on CPU before running Build. |
| `build` | Prepared `sample.json` + saved regions or independent sites | Docking poses (`build.json` and `build/`) | Skip Find and Match and run docking directly from saved regions, optionally guided by `decisions.json`. |

## Directory convention for staged runs

Choose **one workflow** below and start its commands from the repository root. If you switch workflows, move previous `predictions/`, `saved/` and `visualization/` directories aside first, while you can reuse `prepared/`.

```text
My_tasks/task_1/
├── raw/              # Original inputs
├── reference/        # Optional comparison structure
├── prepared/         # Prepared sample
├── predictions/      # Current results read by visualize.sh
├── saved/            # Find or Find + Match results kept for staged Build
├── visualization/    # Portable folder created by visualize.sh
└── decisions.json    # Optional manual overrides
```

- Keep `decisions.json` outside `predictions/`. Use a fresh output directory for each `infer`, `plan` or `build` command. Existing directories are left untouched.
- Start with no `saved/` directory so `mv predictions saved` renames the directory. Keep `saved/` intact whenever you repeat just the Build step.
- Each export creates a new `visualization/`. Copy the entire folder to your computer and open `visualization/open.py` in a fresh ChimeraX window using **File → Open**. The commands below move the previous folder into a separate `review.*` directory before re-exporting.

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
- Open `visualization/open.py` and turn on **Find blobs** in the **Models** panel. The surfaces are hidden initially.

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

Open `visualization/open.py`, turn on **Find blobs**, and note the `Blob <id>` numbers you want to dock.

### Step 2: Create `My_tasks/task_1/decisions.json`

Save the file at **`My_tasks/task_1/decisions.json`** (directly in the task directory, alongside `prepared/` and `predictions/`). Example for 9BJJ docking ATP at region 0 and A1AP0 at region 8:

```json
[
  {
    "blob_id": 0,
    "action": "dock",
    "smiles": "[H]OC1([H])C([H])(n2c([H])nc3c(N([H])[H])nc([H])nc32)OC([H])(C([H])([H])OP(=O)(O[H])OP(=O)(O[H])OP(=O)(O[H])O[H])C1([H])O[H]",
    "seed": 0
  },
  {
    "blob_id": 8,
    "action": "dock",
    "smiles": "[H]c1oc([H])c(C(=O)N([H])c2c([H])c([H])c3c(c2[H])Sc2c([H])c([H])c([H])c([H])c2C(=O)N3C([H])([H])C([H])([H])OC([H])([H])[H])c1[H]",
    "seed": 8
  }
]
```

### Step 3: Run Build and visualize both blobs and poses

Keep the Find output in `saved/`, then run Build. Pass this original directory to the exporter with `--regions`.

```bash
mv predictions saved
ligandseek build prepared/sample.json --candidates saved/find.json --decisions decisions.json --output predictions
if [ -d visualization ]; then review=$(mktemp -d ./review.XXXXXXXX) && mv visualization "$review/"; fi
bash ../../visualization/visualize.sh . --regions saved
```

To try another decision, edit `decisions.json`, move `predictions/` to an unused name such as `predictions-1/`, then rerun the last three lines. Keep `saved/` intact.

---

## 3. Semi-automated workflow (Find + Match → Review/Plan → Build)

Use this three-step workflow when you want Match to propose ligand identities first, review the blobs and docking plan yourself, optionally adjust individual assignments in `decisions.json`, and then run docking.

### Step 1: Run Find + Match (stop before docking) and visualize

```bash
cd My_tasks/task_1
ligandseek infer prepared/sample.json --until match --output predictions
bash ../../visualization/visualize.sh .
```

Open `visualization/open.py` and enable **Find blobs** and **Ligand identities → Match labels** to see each assignment in 3D. Compare the short IDs with the input SMILES in the **Ligand identities** window. Check `predictions/match.json` to see each region's `foreground_probability`, `identity_scores`, and `predicted_smiles`.

### Step 2: Review the automatic plan and optionally write `decisions.json`

Run `plan` (fast, CPU-only) to inspect the proposed docking requests before running Build.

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
    "smiles": "[H]c1oc([H])c(C(=O)N([H])c2c([H])c([H])c3c(c2[H])Sc2c([H])c([H])c([H])c([H])c2C(=O)N3C([H])([H])C([H])([H])OC([H])([H])[H])c1[H]",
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

- `blob_id` (required for a Blob override only): integer region identifier from `find.json` or `match.json` (matches `Blob <id>` in ChimeraX).
- `action` (optional, default `"auto"`): `"dock"` (dock with `smiles`, or `predicted_smiles` if `smiles` is omitted; counts toward `--k`), `"skip"` (exclude region), or `"auto"` (keep automatic filtering/identity; useful for overriding only `seed`).
- `smiles` (optional): any SMILES from `sample.json`, or a new SMILES not listed in `sample.json` (prepared once when first supplied).
- `seed` (optional): integer seed overriding the default `(build_seed + blob_id) mod 2^32`.

Preview the revised plan in a separate directory so you can compare it with `plan/plan.json`.

```bash
ligandseek plan prepared/sample.json --candidates predictions/match.json --decisions decisions.json --k 11 --output plan-revised
```

### Step 3: Run Build and visualize both blobs and poses

Keep the Find and Match output in `saved/` and provide it to the exporter with `--regions`. Omit `--decisions decisions.json` if you did not create that file. The visualization reads the original Match assignments recorded in the Build plan and distinguishes them from any manual substitutions.

```bash
mv predictions saved
ligandseek build prepared/sample.json --candidates saved/match.json --decisions decisions.json --k 11 --output predictions
if [ -d visualization ]; then review=$(mktemp -d ./review.XXXXXXXX) && mv visualization "$review/"; fi
bash ../../visualization/visualize.sh . --regions saved
```

To dock again without repeating Find or Match, edit `decisions.json`, move `predictions/` to an unused name such as `predictions-1/`, then rerun the last three lines. Keep `saved/` intact.

---

## 4. Dock at a point in ChimeraX

Starting in the task directory, export the prepared sample with `bash ../../visualization/visualize.sh .`. Open the folder on your desktop and choose **Open docking workbench**. [Choose centers and save your decisions](visualization/README.md#4-edit-docking-decisions). Transfer the resulting `decisions.json` back to the task directory.

For a list containing only XYZ sites, run the following commands from that directory.

~~~bash
ligandseek plan prepared/sample.json --decisions decisions.json --output planned
ligandseek build prepared/sample.json --decisions decisions.json --output docked
mv visualization original_view
bash ../../visualization/visualize.sh . --predictions docked
~~~

For mixed requests, also supply `--candidates predictions/match.json` to Plan and Build, then add `--regions predictions` to the final export. Sites consume the shared `--k` budget first. Each site has a zero-based ID independent of Blob numbering. See the [request format](Infer/README.md#dock-at-independent-sites).

## CLI options reference

| Option | Commands | Default / behavior |
| --- | --- | --- |
| `sample` | All | Required positional argument: `raw.json` for `prepare`/`run`, or prepared `sample.json` for `infer`/`plan`/`build`. Relative paths inside the JSON are resolved relative to that JSON file. |
| `--cpu N` | All | Limit execution to N logical CPUs. Overrides `LIGANDSEEK_CPU`. See [CPU limits](#cpu-limits). |
| `--quiet` | All | Hide progress updates. Also available as `LIGANDSEEK_QUIET=1`. |
| `--output` | All | Required output directory (resolved relative to the current working directory). For `prepare`, the directory must not exist. For `run`, both `<output>/prepared/` and `<output>/predictions/` must be new. For `infer`, `plan`, and `build`, `<output>` must not exist, even as an empty directory. |
| `--models` | All | Path to the shared model assets directory. Defaults to `LIGANDSEEK_MODELS` from `environment.sh`. Optional for `plan`; when supplied to `plan`, unlabeled candidate SMILES are classified so `wide` filtering can identify small molecules. |
| `--candidates` | `plan`, `build` | Omit for independent XYZ sites. For Blob decisions, give the path to `find.json` or `match.json` from the same sample. Stored scores are read using that file's `identity_smiles` and mapped onto the current sample's sorted exact identity order. |
| `--until` | `infer`, `run` | Last stage to execute: `find`, `match`, or `build` (default: `build`). |
| `--scope` | `infer`, `run`, `plan`, `build` | Automatic candidate filter (default: `wide`). `wide` docks candidates classified as `small_molecule` (or unknown type); `narrow` additionally applies ground-truth eligibility from `--reference` when available; `all` removes the small-molecule type filter. |
| `--k` | `infer`, `run`, `plan`, `build` | Non-negative integer cap on docking requests per sample. Omit for no limit; `0` ranks and evaluates candidates without submitting docking requests. |
| `--foreground-threshold` | `infer`, `run`, `plan`, `build` | Optional float in `[0, 1]`. Automatic requests below this Match foreground probability are skipped (`below_foreground_threshold`). Disabled by default; equal or unknown probabilities pass. |
| `--decisions` | `infer`, `run`, `plan`, `build` | Optional path to a JSON array of independent sites and per-region overrides (`blob_id`, `action`, `smiles`, `seed`). |
| `--reference` | `infer`, `run`, `plan`, `build` | Optional ground-truth reference JSON used only when `--scope narrow` is set. |
| `--find-seed` | `infer`, `run` | Integer RNG seed for Find (default: `0`). |
| `--match-seed` | `infer`, `run` | Integer RNG seed for Match (default: `0`). |
| `--seed` | run, infer, plan, build | Set the same seed for Find, Match and each docking request. Individual request seeds take precedence. CryoAtom2 keeps its own defaults. |
| `--no-stereo` | run, infer, plan, build | Disable the explicit stereo check in Build ranking. Sampling is unchanged. |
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
- [visualization/README.md](visualization/README.md) — Portable folder export, ligand identities and viewer controls.
