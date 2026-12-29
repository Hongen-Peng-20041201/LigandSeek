# Find candidate regions

`find.json` gives region identifiers, centers, scores, and selection status. Find keeps connected regions with at least eight voxels for local inference. Match receives all of these candidates, including those with `selected: false`.

Read `inputs.py` for map and receptor preparation, then `find()` in `__init__.py` for the whole-map scan, local inference, Gaussian scoring and center calculation.

Find copies each supplied `.npy` density array and its matching `.npz` metadata unchanged. It checks that both volumes are three-dimensional, share the same grid and overlap the receptor bounding box.

## Find outputs

| Path under `find/` | Contents |
| --- | --- |
| `probability/probability_map.npz` | Whole-map ligand probability array with shape `(Z,Y,X)`, plus world origin and voxel spacing. |
| `blobs/F2_blobs.npz` | Connected regions from the frozen probability threshold. `voxel_offsets` partitions the concatenated region voxel indices and probabilities. |
| `centered/F2_centered.npz` | Features for Match, stored for the local boxes referenced by `centered_box_index`. |
| `inputs/` | Density grids and receptor tokens used to construct the stage inputs. |

If `voxel_offsets` is `[0,10,25]`, the second region uses entries 10 through 24 of `voxel_index_global_zyx` and `source_probability`. See [prepared sample and prediction fields](../../README.md).

For each local box, Find reconstructs the full grid corner from `box_origin_world`, `box_start_zyx` and `voxel_size_world` in float64. It averages the global ZYX indices of the **full** connected region, reverses the axes to XYZ and adds half a voxel before converting to ångströms. This preserves the rounding of the stored box geometry used for docking. For example, the first voxel of a grid with corner `[0,0,0]` and spacing `[1,1,1]` has center `[0.5,0.5,0.5]` Å.
