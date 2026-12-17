# Pre-packaged large examples (`Big_Instance`)

**New to LigandSeek?** The [Run an example section of the project README](../README.md#run-an-example) covers everything you need to download, run, and visualize 9PXM. Use this guide only for directory details, the other three examples, and rerun notes.

## Available examples

All archives are hosted on the [v1.0.0 release page](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0). Each archive extracts into its corresponding `Big_Instance/<id>/` directory:

| Directory | Archive | Notes |
| --- | --- | --- |
| `Big_Instance/9pxm/` | `9pxm.tar.gz` | Recommended starting example; `--k 12`. |
| `Big_Instance/5jul/` | `5jul.tar.gz` | `--k 16`. |
| `Big_Instance/9k5e/` | `9k5e.tar.gz` | `--k 12`. Original experimental map is hosted separately as `9k5e-map.tar.gz` due to GitHub release upload size limits; you can run and visualize 9K5E without downloading it. |
| `Big_Instance/9bjj/` | `9bjj.tar.gz` | `--k 11`, `--build-seed 43200000` (with `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`). |

These large examples are sized for an 80 GB NVIDIA GPU (Ampere, Ada, or Hopper).

## Example directory structure

Each extracted example includes **already-prepared** inputs (`input/`), optional reference structures for visualization (`reference/`), precomputed predictions (`output/`), and a reproduction script (`run.hsh`). For example, after extracting `9bjj.tar.gz` in `Big_Instance/9bjj/`:

```text
Big_Instance/9bjj/
├── input/                  # Prepared inputs for prediction
│   ├── sample.json         # Input manifest pointing to files below
│   ├── emd_44634.map.gz    # Experimental density map
│   ├── *.cif               # Prepared receptor structure
│   ├── sim.npy, sim.npz    # Simulated receptor density on the same grid
│   └── embeddings/         # Precomputed SMI-TED ligand embeddings
├── reference/              # Deposited structure for visualization comparison
│   └── reference.cif
├── output/                 # Precomputed predictions (run.json, find/match/plan/build.json, build/)
└── run.hsh                 # Script to reproduce the predictions
```

You can [visualize the supplied predictions](../visualization/README.md) immediately from the repository root (for example `bash visualization/visualize.sh Big_Instance/9bjj`).

> **Layout note:** Pre-packaged examples use `input/` + `output/`, whereas new tasks created with `ligandseek prepare` / `ligandseek run` use `prepared/` + `predictions/` (see [GUIDE.md](../GUIDE.md)). `visualization/visualize.sh` supports both paired layouts.

## Rerunning examples and notes

- **Choose `--output` carefully.** If the directory specified by `--output` contains a `run.json` file, LigandSeek deletes and recreates that entire directory before running. Keep `input/`, `reference/`, and other important files outside it.
- **Preserving supplied predictions.** Running `bash run.hsh` replaces `output/`. To keep the precomputed predictions intact, edit `--output` in `run.hsh` to a new directory name (or rename `output/` first) before rerunning. Note that `visualization/visualize.sh` expects the active prediction directory to be named `output/` when paired with `input/`.
- **Re-exporting visualizations.** If you visualize an example before and after rerunning `run.hsh`, remove or move the earlier `visualization/` directory and `visualization.cxs` file before running `visualization/visualize.sh` again.
- **9K5E original density map.** Because of GitHub release file size limits, the original experimental map for 9K5E is provided separately as `9k5e-map.tar.gz` on the [v1.0.0 release page](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0). You can run and visualize 9K5E without downloading it.
