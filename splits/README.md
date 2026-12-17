# Dataset splits

All TSV files in this directory are headerless. Each record identifies one sample.

- `find_train.tsv`, `find_validation.tsv`, `find_calibration.tsv`, `find_held_out.tsv`, and `find_test.tsv` contain EMDB ID and PDB ID. The 179-pair test set is a subset of the held-out set.
- `build_train.tsv`, `build_validation.tsv`, and `build_test.tsv` contain PDB ID, structure-model revision, and the small-molecule instance identifier in that revision's mmCIF. The identifier is `label_asym_id`, with `@model_num` when necessary, as in `H@1`. Each deposited instance appears once per file.
