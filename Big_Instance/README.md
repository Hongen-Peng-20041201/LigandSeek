# Pre-packaged large examples (`Big_Instance`)

**New to LigandSeek?** The [Run an example section of the project README](../README.md#run-an-example) covers everything you need to download, run, and visualize 9PXM. Use this guide only for directory details, the other three examples, and rerun notes.

## Available examples

All archives are hosted on the [v1.1.0 release page](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.1.0). Extract each archive inside its corresponding `Big_Instance/<id>/` directory.

| Directory | Archive | Notes |
| --- | --- | --- |
| `Big_Instance/9pxm/` | `9pxm.tar.gz` | Recommended starting example with `--k 12`. |
| `Big_Instance/5jul/` | `5jul.tar.gz` | `--k 16`. |
| `Big_Instance/9k5e/` | `9k5e.tar.gz` | `--k 12`. Original experimental map is hosted separately as `9k5e-map.tar.gz` due to GitHub release upload size limits. You can run and visualize 9K5E without downloading it. |
| `Big_Instance/9bjj/` | `9bjj.tar.gz` | `--k 11`, `--build-seed 43200000` (with `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`). |

These large examples are sized for an 80 GB NVIDIA GPU (Ampere, Ada, or Hopper).

## Example directory structure

Each example uses the same directories as a [new task](../GUIDE.md). The repository supplies `run.hsh`. The release archive supplies the data.

```text
Big_Instance/9bjj/
├── raw/                  # raw.json, experimental map and protein FASTA
├── prepared/             # sample.json and the prepared inputs used for inference
├── predictions/          # Supplied results, replaced on rerun
├── reference/            # Deposited structure for comparison
└── run.hsh
```

Keep `raw/` with `prepared/`. In 9BJJ, `prepared/sample.json` reads the map directly from `raw/`. Its `raw.json` was reconstructed from the historical inputs. The archived run started from `sample.json` and has no recorded `prepare.json`.

For 9K5E, extract `9k5e-map.tar.gz` in `Big_Instance/9k5e/` only if you need the original map for preparation. The main archive contains everything needed for inference and visualization.

## Rerunning an example

Run `bash run.hsh` from the example directory with the LigandSeek environment loaded. This uses the supplied `prepared/sample.json` and **replaces `predictions/`**. Move `predictions/` aside first if you want to keep the supplied results. Never put personal files in the prediction directory.

The scripts rerun the full inference pipeline. For 5JUL, 9K5E and 9PXM, the archived `run.json` records the final Build step from saved Match results. For 9BJJ, `run.json` lists `k` as `null`, while `plan.json` records `k = 11` and 11 docking requests. The 9BJJ script keeps `--k 11` to match that plan.

To [visualize the current predictions](../visualization/README.md), run `bash visualization/visualize.sh Big_Instance/9bjj` from the repository root, replacing `9bjj` with your example ID. Move any previous `visualization/` folder aside before exporting again.
