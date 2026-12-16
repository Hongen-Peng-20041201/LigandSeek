# Visualize LigandSeek results

You can export a ChimeraX session on a Linux server without a GPU or a desktop. Visualization is optional.

Run the commands from the LigandSeek repository root. If you just ran the example in `Big_Instance/9pxm`, return to the root first.

```bash
cd ../..
```

## 1. Install ChimeraX

Already have ChimeraX? Skip to [step 2](#2-visualize-your-results) and use `--chimerax` to specify its location. To run ChimeraX only on your own computer, [go to step 3](#3-export-materials-only).

If you have read and accepted the [UCSF ChimeraX noncommercial license](https://www.rbvi.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.3/linux/ChimeraX-1.3.tar.gz), run the following command once.

```bash
bash visualization/install_chimerax.sh --accept-chimerax-noncommercial-license
```

This downloads and verifies ChimeraX 1.3, tests session export and installs it in `ChimeraX/`. An existing executable there is reused.

## 2. Visualize your results

```bash
bash visualization/visualize.sh Big_Instance/9pxm
```

Replace `Big_Instance/9pxm` with your sample directory, such as `result` from `ligandseek run raw.json --output result`.

- **`visualization.cxs`** contains all structures and maps. Copy this file to your computer and open it in ChimeraX.
- **`visualization/`** contains the materials used to create the session.

To use a different ChimeraX installation, specify its executable instead.

```bash
bash visualization/visualize.sh Big_Instance/9pxm --chimerax /path/to/bin/ChimeraX
```

On a desktop, add `--gui` to use the display's OpenGL driver.

## 3. Export materials only

```bash
bash visualization/visualize.sh Big_Instance/9pxm --materials-only
```

This creates only `visualization/` and skips ChimeraX. Copy the entire directory to your computer. In a fresh ChimeraX window, choose **File → Open** and select `visualization/open.py`. It opens the scene and saves `visualization.cxs` beside the directory.

## 4. Explore the ChimeraX session

Expand groups in the **Models** panel to show or hide individual objects.

| Group | Initial view |
| --- | --- |
| Receptors | A pale blue surface shows the reference receptor when available, otherwise the input receptor. |
| Experimental density | Hidden. |
| Reference small molecules | Shown in cyan. Each molecule has an eligibility label. |
| Other reference ligands | Hidden. |
| Predicted poses | Each site has up to five poses ranked by the model. Rank 1 is pink and visible. The others are hidden. |
| Find blobs | All hidden. Find labels high-confidence regions independently of docking decisions. |

To include a reference structure, place it at `reference/reference.cif` under the sample directory, aligned to the map. The reference does not affect pose ranking.

## 5. Troubleshooting

**LigandSeek environment missing or incomplete.** The scripts load the default environment automatically. For a custom installation, run `source /path/to/environment.sh` first.

**Download failed.** Download [ChimeraX-1.3.tar.gz from UCSF](https://www.rbvi.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.3/linux/ChimeraX-1.3.tar.gz) and install the local archive. You can also supply another compatible Linux tar archive. Only automatic downloads are checked against the official 1.3 checksum.

```bash
bash visualization/install_chimerax.sh "$HOME/Downloads/ChimeraX-1.3.tar.gz"
```

**Missing `libGLU.so.1`.** LigandSeek normally supplies this library. If installation failed, pass a compatible library as the second argument to the local archive command above. For an existing installation, put a copy in the repository.

```bash
mkdir -p ChimeraX/compat
cp -Ln /path/to/libGLU.so.1 ChimeraX/compat/
```

**Outputs already exist.** Move any existing `visualization.cxs` and `visualization/` out of the sample directory before exporting again.
