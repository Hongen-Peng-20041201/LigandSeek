# LigandSeek user guide

## Example directory structure

Each example includes prepared inputs, reference structures, and precomputed predictions. After extracting the 9PXM archive in `Big_Instance/9pxm/`, you should see the following files and directories.

```text
9pxm/
├── input/          # Prepared inputs for prediction
│   └── sample.json # Paths to the input files
├── reference/      # Deposited structures for comparison
├── output/         # Precomputed predictions
└── run.hsh         # Script to reproduce the predictions
```

You can [visualize the supplied predictions](visualization/README.md) immediately. To reproduce them, run `bash run.hsh` from the example directory.

### Notes

- Because of the limitation upload size of git release, the original experimental map is available separately as `9k5e-map.tar.gz` on the [release page](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0). You can run and visualize 9K5E without downloading it.

- Choose the output directory carefully. If the directory specified by `--output` contains a `run.json` file, LigandSeek deletes and recreates the entire directory. Keep inputs, reference structures, and other important files outside it.

- To keep the supplied predictions, change `--output` in `run.hsh` to a new directory before rerunning the example.

## Prepare a new sample

The following example uses an existing receptor aligned to the experimental map. Save it as `raw.json` and adjust the file names and resolution for your sample.

```json
{
  "sample_id": "demo",
  "experimental_map": "experiment.mrc",
  "receptor_cif": "receptor.cif",
  "resolution": 3.0,
  "smiles": ["CCO", "CCN"]
}
```

Paths inside the JSON file are relative to that file. Supply `protein_fasta`, `rna_fasta`, or `dna_fasta` to predict a receptor from the corresponding sequences with CryoAtom2. If no receptor and no sequence are supplied, CryoAtom2 uses its sequence-free mode. When providing a previously predicted CryoAtom2 structure as `receptor_cif`, set `receptor_source` to `"ca2"`. For a deposited receptor, the default is `"deposited"`.

```bash
ligandseek prepare raw.json --output prepared
ligandseek infer prepared/sample.json --output predictions
```

`ligandseek run raw.json --output result` performs the same stages and writes `result/prepared/` and `result/predictions/`. Choose a new preparation directory. When using run, result/prepared/ must be absent. To repeat prediction from existing prepared inputs, use infer. Prepare places the experiment and simulated receptor densities on the same grid, writes candidate embeddings, and records the input and generated file paths.

## Inspect predictions

| Path under the prediction directory | Contents |
| --- | --- |
| `run.json` | The resolved sample, command options, and model directory. |
| `find.json` | Candidate regions and their centers in map-world XYZ coordinates in ångströms. |
| `match.json` | Foreground probabilities and candidate identity scores for those regions. Score arrays follow `identity_smiles`. |
| `plan.json` | Proposed docking requests and chosen SMILES, indexed by Find's `blob_id`. |
| `build.json` | Submitted docking requests with status, pose paths relative to its build/ subdirectory, and the selected original sample indices. |
| `build/<blob_id>/poses.sdf` | Poses for a successful request. Read the indexed path in `build.json`. |
| `build/<blob_id>/ranking.json` | Per-pose metrics and the selected pose index. |

Run these commands from the same directory used to prepare the sample. The first stops after Match; the second docks from those saved regions.

```bash
ligandseek infer prepared/sample.json --until match --output review
ligandseek build prepared/sample.json --candidates review/match.json --output poses
```

Pass `--k 11` to limit a run to 11 docking requests. Pass `--decisions decisions.json` to override the action, identity, or seed of individual requests. Use `plan` to inspect the resulting requests before docking. For example, `[{"blob_id":17,"action":"dock","smiles":"CCN","seed":123}]` explicitly selects a ligand and seed for region 17.

## Dataset splits

All TSV files under `splits/` are headerless. Each record identifies one sample.

- `find_train.tsv`, `find_validation.tsv`, `find_calibration.tsv`, `find_held_out.tsv`, and `find_test.tsv` contain EMDB ID and PDB ID. The 179-pair test set is a subset of the held-out set.
- `build_train.tsv`, `build_validation.tsv`, and `build_test.tsv` contain PDB ID, structure-model revision, and the small-molecule instance identifier in that revision's mmCIF. The identifier is label_asym_id, with @model_num when necessary, as in H@1. Each deposited instance appears once per file.
