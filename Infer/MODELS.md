# Model assets

Install one shared model directory for all samples. `LIGANDSEEK_MODELS` supplies the default, and `--models` overrides it. The stage executables use the installed scientific libraries.

| Path in the model directory | Purpose |
| --- | --- |
| `find/config.yaml`, `find/model.ckpt` | Find network and weights for whole-map probabilities and local features. |
| `find/runtime.yaml` | Inference window and batching parameters. |
| `find/calibration/{ca2,deposited}/F2_semantic.json` and `F2_gaussian.json` | Connected-region extraction and scoring for the selected receptor source. |
| `match/BEST.pt` | Match network and foreground classification settings. |
| `build/train.yml`, `build/step=24800.ckpt` | Density-conditioned Build sampler and weights. |
| `libraries/` | Scientific libraries imported by the stage processes. |
| `ccd/` | Cached chemical component templates and the full `components.cif.gz` dictionary. |

The Build interpreter can be selected through `LIGANDSEEK_BUILD_PYTHON`. `LIGANDSEEK_PREPARE_PYTHON` identifies the chemistry interpreter. The installer records both paths.
