# Prepared samples and docking requests

`sample.json` describes a single sample. Its `experimental_map`, `simulated_map`, and `receptor_cif` fields point to the map, simulated density, and receptor. `receptor_source` selects the matching calibration, for example `"ca2"`. The ordered `identities` array holds SMILES and embedding paths. For example, `{"smiles":"CCO","embedding":"smi_ted_289m/demo/candidate_0.npz"}` identifies a single embedding.

| Prediction file | Fields used for selection |
| --- | --- |
| `find.json` | `candidates` holds one record per candidate region. `blob_id` identifies the region and `center_xyz_A` gives its map-world XYZ center in ångströms, such as `[12.5,-3.0,8.25]`. |
| `match.json` | `identity_smiles` defines the order of each candidate's `identity_scores`. `predicted_smiles` records the selected identity, and `foreground_probability` records its foreground score. |
| `plan.json` | The request list records each region's selection, `chosen_smiles`, and `sampling_seed`. `--k` limits the number of selected docking requests. |
| `build.json` | Each submitted request records `blob_id`, `docking_rank`, `status`, `pose_file`, and `top1_sample_index`. The pose path is relative to the prediction directory's build/ subdirectory. top1_sample_index is the original sample index, while sdf_index is the position inside the SDF. A failed request can have null pose fields. |

A decision file can contain `[{"blob_id":17,"action":"dock","smiles":"CCN","seed":123}]`. This uses `CCN` and seed 123 for region 17. Actions are `auto`, `dock`, and `skip`. The `blob_id` refers to the region identifier stored in `find.json` or `match.json`.
