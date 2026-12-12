# Build and rank ligand poses

`build.json` lists the actual docking requests by `docking_rank`. The directory `build/<blob_id>/` holds each request's results.

| File | Contents |
| --- | --- |
| `scientific_input.json` | Selected SMILES, predicted center in XYZ ångströms, and the request seed. |
| `candidates.json` | Original sample indices and pose status, including failed samples. |
| `poses.sdf` | Successful poses, linked to candidate records by zero-based `sdf_index`. |
| `confidence.npz` | Confidence values aligned with the molecules in the SDF. |
| `ranking.json` | Per-pose scoring and the original sample index of the top-ranked pose. |

For example, if samples 0 and 1 fail, a successful sample 2 can have `sample_index=2` and `sdf_index=0`. The filenames to use for a request are recorded in the prediction summaries.
