# Find candidate regions

`find.json` gives region identifiers, centers, scores, and selection status. The center is the mean of the voxels in the full connected region, reported in map-world XYZ coordinates in ångströms.

| Path under `find/` | Contents |
| --- | --- |
| `probability/probability_map.npz` | Whole-map ligand probability array with shape `(Z,Y,X)`, plus world origin and voxel spacing. |
| `blobs/F2_blobs.npz` | Connected regions from the frozen probability threshold. `voxel_offsets` partitions the concatenated region voxel indices and probabilities. |
| `centered/F2_centered.npz` | Features for Match, stored for the local boxes referenced by `centered_box_index`. |
| `inputs/` | Density grids and receptor tokens used to construct the stage inputs. |

If `voxel_offsets` is `[0,10,25]`, the second region uses entries 10 through 24 of `voxel_index_global_zyx` and `source_probability`. See [prepared sample and prediction fields](../../README.md).
