# Visualize LigandSeek results

Export one folder on Linux and open it on your desktop. The export needs LigandSeek and runs on CPU without a graphical desktop or ChimeraX.

## 1. Export your results

Run this command from the LigandSeek repository root. If you just ran the example in `Big_Instance/9pxm`, run `cd ../..` first.

```bash
bash visualization/visualize.sh Big_Instance/9pxm
```

Replace `Big_Instance/9pxm` with your task directory, such as `My_tasks/task_1`. You can export as soon as Prepare writes `prepared/sample.json`. If `predictions/` exists, the exporter also reads that run. To compare against a deposited structure, include an aligned `reference/reference.cif` before exporting.

The command creates `visualization/` inside the task directory. Move any previous export aside first. The default LigandSeek environment loads automatically. For a custom installation, run `source /path/to/environment.sh` before exporting.

**Separate runs.** Use `--predictions` to select the output directory of Infer, Plan or Build. For example, to inspect a separate Build run alongside the Find regions it used, run

```bash
bash visualization/visualize.sh My_tasks/task_1 \
  --predictions My_tasks/task_1/docked \
  --regions My_tasks/task_1/predictions
```

Both paths refer to directories containing `run.json`, relative to your current working directory or absolute. Use `--regions` only with the original Infer run that supplied the candidates. Omit it for independent XYZ sites. A Plan preview shows the decisions without any Build poses.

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
- **`M1`, `M2`, …** identify new ligands supplied manually. An arrow shows a manual choice in the plan, including a specific input for a shared model identity. Check Build and Result for actual submissions. A **Build** label alone indicates docking without a recorded Match assignment.
- For known sites such as 9OUL, look under **Predicted poses (known site)** and **Build labels**. The blob number identifies the supplied site.

Open `ligand_identities.tsv` to review each decision. A row identifies either a Find region (`blob_id`) or an independent center (`site_id`). Blob 0 and Site 0 are separate requests. `center_xyz_A` uses world XYZ coordinates in ångströms. `chosen_smiles` records the planned choice. A submitted request also has a Build `status`. `stereo` records the run setting and `stereo_source` reports how the scorer chose a template when available.

## 4. Edit docking decisions

In the **Ligand identities** window, click **Open docking workbench**. The results table shows the exported Match call, Build choice, plan and execution status. The **Next run** list contains your edits. The window works offline.

1. Choose **New site** to start at the current center of rotation. To start at a Blob center, select the Blob and click **Use center as site** or **Move**. This creates an independent draft and leaves the Blob unchanged. You can also select a site in **Next run** to adjust it.
2. Click **Place** and left-click once in the view. The point snaps to the center of the frontmost displayed atom under the cursor, including atoms in visible reference ligands and predicted poses. Check the model and atom shown in the panel. Surfaces and markers are ignored. If you miss all atoms, the point stays at its current depth under the cursor. To target a receptor atom, show its **Atoms** model first.
3. **Move** starts automatically after placement. You can also click **Move** directly. Look for the red point, the **Finish move** button and the active site number. Only one site is shown for editing. A draft number counts independent sites in the next run, starting at zero.

| While moving a site | Effect |
| --- | --- |
| Left-drag the red point | Move across the screen at constant depth. The point stays under your grip even behind a translucent surface. |
| Start dragging elsewhere | Use the normal ChimeraX controls, even if you cross the point. |
| Arrow keys | Move left, right, up or down in the current view. Turn Num Lock off for keypad arrows. |
| **W** / **S** | Move deeper into the scene / nearer to you. **Farther** and **Nearer** do the same. |

Each key press moves the site by 0.5 Å. Hold a key to repeat. After typing in a field or the command line, click the graphics view to resume. The scene opens in orthographic projection. Rotating changes the movement directions. Zooming preserves the step size. The XYZ fields always use the original map coordinates in ångströms.

Click **Finish move** to turn the point orange and keep editing the draft. Choose an input ID to fill its original SMILES or type a new string. Each independent site needs a SMILES. For a Blob override, you can edit the action and leave SMILES empty to keep the Match assignment. Optionally set a seed from 0 to 4294967295.

Click **Add decision** or **Update decision** to confirm the edit and end movement. If you switch targets or save with unconfirmed edits, choose whether to confirm, discard or return to editing. **Remove** deletes the selected decision. **Import** replaces the queue with an existing file.

Use **Save as** to write the confirmed entries to `decisions.json`. An independent site stores only `center_xyz_A`, `smiles` and an optional `seed`. Copy the file back to the task directory. [Preview the plan and run Build](../ADVANCED_GUIDE.md#4-dock-at-a-point-in-chimerax) on the server.

Each Blob accepts one decision. Use independent sites to test multiple ligands at one center. Keep the complete visualization folder together. Its interactive controls reopen through `open.py`.

## 5. Save an optional snapshot

Use **File → Save** to save your current view as `visualization/visualization.cxs`. The scene uses in-memory maps. If you add external maps, choose the option to copy maps into the session before sharing it. Open `open.py` again for the interactive identity table. It leaves any saved session untouched.

### How the export works

Start with [visualize.py](visualize.py) for input paths and the files listed in `manifest.json`. [predictions.py](predictions.py) pairs each request with its region or independent site and reads the saved pose ranks. [identity_table.py](identity_table.py) links the original input order to the model’s SMILES and writes the TSV. [reference.py](reference.py) handles the optional deposited structure. On the desktop, [open.py](open.py) reads the manifest and loads [bench.py](bench.py) for interactive editing.
