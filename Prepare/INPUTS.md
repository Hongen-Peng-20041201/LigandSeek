# Prepared sample files

Prepare writes one directory for each input map.

| File or directory | Contents |
| --- | --- |
| `sample.json` | Receptor, experiment and simulated map paths, receptor source, and ordered identity records. |
| `receptor.cif` | Receptor in the experiment's world coordinate system. |
| `exp.npy`, `sim.npy` | Experimental and simulated densities sampled on the same grid. |
| `exp.npz`, `sim.npz` | Grid geometry. `origin` and `voxel_size` are XYZ vectors in ångströms and ångströms per voxel. |
| `smi_ted_289m/<sample_id>/candidate_<i>.npz` | A 768-value embedding for identity `i`, when the encoding succeeds. |
| `prepare.json` | Raw input paths, identity normalization, and the tools used during preparation. |

Density arrays use ZYX spatial order. The world center of the voxel at ZYX index `[2,4,6]` is `origin + [6.5,4.5,2.5] * voxel_size`. Each identity in `sample.json` has a canonical non-isomeric SMILES. For example, the identity `{"smiles":"CCO","embedding":null}` is present but has no usable embedding.
