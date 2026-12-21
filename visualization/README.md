# Visualize LigandSeek results

Export one folder on Linux and open it on your desktop. The export needs LigandSeek and runs on CPU without a graphical desktop or ChimeraX.

## 1. Export your results

Run this command from the LigandSeek repository root. If you just ran the example in `Big_Instance/9pxm`, run `cd ../..` first.

```bash
bash visualization/visualize.sh Big_Instance/9pxm
```

Replace `Big_Instance/9pxm` with your task directory, such as `My_tasks/task_1`. It must contain `prepared/sample.json` and `predictions/run.json`. To compare against a deposited structure, include an aligned `reference/reference.cif` before exporting.

The command creates `visualization/` inside the task directory. Move any previous export aside first. The default LigandSeek environment loads automatically. For a custom installation, run `source /path/to/environment.sh` before exporting.

## 2. Open the folder in ChimeraX

1. Copy the **entire generated `visualization/` folder** to your computer.
2. Start a fresh [UCSF ChimeraX](https://www.rbvi.ucsf.edu/chimerax/) window.
3. Choose **File → Open** and select `visualization/open.py`. Only open scripts from a trusted source.

No LigandSeek installation or plugin is needed on the desktop. Each launch rebuilds the scene from the folder. The **Ligand identities** window opens automatically. Scroll across long SMILES and click **Copy** to copy a complete string.

## 3. Compare assignments and poses

In the **Models** panel, expand **Ligand identities**. Use **Input ligands** to reopen the table and **Match labels** to show short identities in 3D. Turn on **Find blobs** separately to see the surfaces. If the receptor obscures them, hide its surface. In a crowded view, hide **Other blobs** under **Match labels** or rotate the model.

| Group | Initial view |
| --- | --- |
| Receptors | Pale blue reference surface when available, otherwise the input receptor surface. |
| Experimental density | Hidden. |
| Reference small molecules | Shown in cyan with an eligibility label for each instance. |
| Other reference ligands | Hidden. |
| Predicted poses | Up to five poses per site in model rank order. Only rank 1 is visible, in pink. |
| Find blobs and Match labels | Both hidden. Turning on either group shows both **High-confidence blobs** and **Other blobs** where available. |

High confidence refers to the region detected by Find. It says nothing about the confidence of the ligand assignment. Reference structures do not determine ligand assignments or pose ranks.

- **`Blob 0 · L1(FAD)`** means input 1 with CCD ID FAD. Find blobs show the Match assignment when available. Predicted poses show the ligand actually used for docking.
- **`L1`, `L2`, …** follow the original SMILES order recorded during preparation. Invalid inputs retain their numbers. `L1/L2` means two inputs resolve to the same identity. Without a preparation record, the table uses `sample.json` order and names that source.
- **`M1`, `M2`, …** identify new ligands supplied manually. An arrow shows a manual change from the Match assignment to the docked ligand. A **Build** label alone indicates docking without a recorded Match assignment.
- For known sites such as 9OUL, look under **Predicted poses (known site)** and **Build labels**. The blob number identifies the supplied site.

Open `ligand_identities.tsv` in the exported folder to compare the input SMILES, Match prediction, docking decision and Build identity for each region.

## 4. Save an optional snapshot

Use **File → Save** to save your current view as `visualization/visualization.cxs`. The scene uses in-memory maps. If you add external maps, choose the option to copy maps into the session before sharing it. Open `open.py` again for the interactive identity table. It leaves any saved session untouched.
