# Prepared sample files

[Prepare](README.md) writes one directory per sample. Infer starts from `sample.json` and resolves paths relative to that file.

```text
prepared/
├── sample.json                 # Inputs for Infer
├── receptor.cif                # Receptor coordinates
├── exp.npy                     # Experimental density
├── exp.npz                     # Experimental grid
├── sim.npy                     # Simulated receptor density
├── sim.npz                     # Simulated grid and resolution
├── smi_ted_289m/<sample_id>/   # One subdirectory named after this sample
│   ├── candidate_<i>.npz       # One vector per encoded identity
│   └── results.jsonl           # One encoding record per identity
├── prepare.json                # Input paths and preparation settings
├── cryoatom2.log               # Only when CryoAtom2 builds the receptor
└── smi_ted.log                 # Encoder command and output
```

## Match input strings to model identities

### `sample.json`

This synthetic example uses the input list `["OCC", "CC", "CCO", " "]`. It illustrates a missing embedding for `CC`.

```json
{
  "sample_id": "demo",
  "experimental_map": "exp.npy",
  "simulated_map": "sim.npy",
  "receptor_cif": "receptor.cif",
  "receptor_source": "ca2",
  "map_convention": "adaligand",
  "identities": [
    {"smiles": "CC", "embedding": null},
    {"smiles": "CCO", "embedding": "smi_ted_289m/demo/candidate_1.npz"}
  ],
  "smiles_inputs": [
    {"input_smiles": "OCC", "identity_index": 1},
    {"input_smiles": "CC", "identity_index": 0},
    {"input_smiles": "CCO", "identity_index": 1},
    {"input_smiles": " ", "identity_index": null}
  ]
}
```

`smiles_inputs` preserves the original order and spelling. Each `identity_index` is a zero-based index into `identities`. Both `OCC` and `CCO` point to identity 1. Blank input has no identity. An identity with `embedding: null` has no usable vector for Match.

Prepare reads each distinct string with RDKit, keeping explicitly written hydrogen atoms. It attempts canonical non-isomeric SMILES even if sanitization fails. If parsing or conversion produces no string, Prepare keeps the trimmed nonempty input. A retained string alone does not establish chemical validity.

`identities` contains each resulting string once, in ascending string order. The exact `smiles` value goes to SMI-TED and identifies the candidate during inference.

### `smi_ted_289m/<sample_id>/candidate_<i>.npz`

`i` is the identity index. Each file contains an `embedding` of 768 float32 values and six scalars.

| Field | Meaning |
| --- | --- |
| `candidate_id` | Integer index `i` (int32) |
| `pdb_id` | Sample ID, such as `demo` |
| `object_key` | Prepared identity string for this sample |
| `prepared_smiles` | Exact string supplied to the encoder |
| `model_smiles` | String used after the encoder's own processing |
| `model_name` | Encoder name |

## Inspect the receptor and maps

### `receptor.cif`

The receptor shares the experimental map's world coordinates. `receptor_source` is `ca2` for a CryoAtom2 receptor or `deposited` for a deposited structure.

### `exp.npy` and `sim.npy`

Both float32 arrays have shape `(1, Z, Y, X)`. The first axis is a single density channel. `Z`, `Y` and `X` count voxels along each spatial axis.

### `exp.npz` and `sim.npz`

The two grids share four fields. `map_convention` records whether Prepare used the training convention (`adaligand`, the default) or the explicitly requested `mrc` convention.

| Field | Meaning |
| --- | --- |
| `origin` | Lower grid corner in world XYZ coordinates, three float32 values in Å |
| `voxel_size` | Actual XYZ spacing, three float32 values in Å per voxel |
| `canonical_shape_zyx` | Spatial dimensions of the density array, three int32 values |
| `schema_version` | Grid format version, uint16 scalar `2` |

The center of voxel `[2,4,6]` in ZYX order is `origin + [6.5,4.5,2.5] * voxel_size` in XYZ order. `sim.npz` also stores the simulation `resolution` in Å (float32) and `chimera_version` (string).

## Check preparation and encoding

### `prepare.json`

`input`, `experimental_map`, `models` and `smi_ted_model` record the original paths. `smiles_inputs` repeats the input mapping in `sample.json`.

- `receptor` records `source`, `mode`, `input_cif`, the `sequences` file paths, `command` and `version`. A CryoAtom2 run also records `elapsed_seconds`.
- `density` records the simulation `resolution` in Å, `resolution_source`, `map_convention`, the Chimera version (`chimera`) and the number of receptor heavy atoms used (`atom_count`).

### `smi_ted_289m/<sample_id>/results.jsonl`

Each line records one `candidate_id`. Prepare links `output_file` in `sample.json` only when `status` is `encoded` and `diagnostics.all_finite` is true. For `model_failed`, inspect `error` and `smi_ted.log`. The encoder can also report `no_smiles` for a missing string. Prepare excludes blank inputs before encoding.

If a step fails, inspect the `prepared.unfinished-*` directory printed at startup. It retains the available settings, program logs and intermediate files.
