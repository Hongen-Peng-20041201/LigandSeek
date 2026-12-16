"""把单次运行的结构、实验图和预测复制到可移植目录. 不在推理目录内写文件."""

import argparse
import ctypes
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from predictions import collect


parser = argparse.ArgumentParser(description="Package a LigandSeek result and save a ChimeraX session.")
parser.add_argument("sample", type=Path, help="Directory containing input/output or prepared/predictions")
parser.add_argument("--chimerax", type=Path, help="Path to the ChimeraX executable")
parser.add_argument("--materials-only", action="store_true", help="Export only the materials without running ChimeraX")
parser.add_argument("--gui", action="store_true", help="Use a desktop OpenGL context for hardware rendering")
args = parser.parse_args()
root = args.sample.resolve(strict=True)
scripts = Path(__file__).resolve().parent
materials = root / "visualization"
session_file = root / "visualization.cxs"
conflicts = [str(p) for p in (materials, session_file) if os.path.lexists(p)]
if conflicts:
    parser.error("Move the previous output before exporting again:\n" + "\n".join(conflicts))
if args.materials_only:
    if args.gui or args.chimerax:
        parser.error("--materials-only cannot be combined with --gui or --chimerax.")
else:
    binary = args.chimerax or scripts.parent / "ChimeraX/bin/ChimeraX"
    if not binary.is_file() or not os.access(binary, os.X_OK):
        parser.error(f"Cannot run {binary}. See visualization/README.md to install ChimeraX, "
                     "specify --chimerax or use --materials-only.")
    if args.gui and not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
        parser.error("--gui requires a desktop display. Omit it for CPU session export.")

layouts = [(root / a, root / b) for a, b in (("input", "output"), ("prepared", "predictions"))
           if (root / a / "sample.json").is_file() and (root / b).is_dir()]
if len(layouts) != 1:
    parser.error("Expected one input/output or prepared/predictions pair in the sample directory.")
prepared, predictions = layouts[0]
runs = [p for p in [predictions, *sorted(predictions.glob("seed_*"))] if (p / "run.json").is_file()]
if len(runs) != 1:
    parser.error(f"Expected a single run.json in {predictions} or one of its seed directories.")
predictions = runs[0]
references = root / "reference"
cif = references / "reference.cif"
if not cif.is_file():
    choices = sorted(p for p in references.glob("*") if p.name.lower().endswith((".cif", ".mmcif", ".cif.gz", ".mmcif.gz")))
    if len(choices) > 1:
        parser.error("Ambiguous reference structures. Name the intended one reference/reference.cif.")
    cif = choices[0] if choices else None


def copy(path: Path) -> str:
    """保留样本内相对路径. 即使已转移运行目录, 也不读取旧机器上的绝对路径."""
    path.resolve(strict=True).relative_to(root)
    relative = path.absolute().relative_to(root)
    if ".." in relative.parts or relative.parts[0] not in (prepared.name, predictions.relative_to(root).parts[0], "reference"):
        raise ValueError(f"Expected an input within this sample: {path}")
    dest = staging / relative
    dest.parent.mkdir(exist_ok=True, parents=True)
    shutil.copyfile(path, dest)
    return relative.as_posix()


# ================================================================================================
with TemporaryDirectory(dir=root, prefix=".visualization-") as scratch:
    staging = Path(scratch) / "visualization"
    sample = json.loads((staging / copy(prepared / "sample.json")).read_text(encoding="utf-8"))
    sample_id = sample["sample_id"]
    if not sample_id or Path(sample_id).name != sample_id or sample_id == "..":
        parser.error("Invalid sample identifier.")
    print(f"Collecting {sample_id} from {root}", flush=True)
    experiment = prepared / sample["experimental_map"]
    if not str(sample["receptor_cif"]).lower().endswith((".cif", ".mmcif", ".cif.gz", ".mmcif.gz")):
        parser.error("Expected a receptor in mmCIF format.")
    scene = {"sample_id": sample_id, "receptor": copy(prepared / sample["receptor_cif"]),
             "source": sample["receptor_source"], "density": copy(experiment), "reference": None, "ligands": []}
    if experiment.suffix.lower() == ".npy":
        scene["grid"] = copy(experiment.with_suffix(".npz"))
    else:
        # 旧样本可能直接携带压缩 MRC. 沿用 Find 的读图和坐标约定, 保留原件及可离线读取的实验网格.
        from ligandseek.find.inputs import prepare_density

        simulation = prepared / sample["simulated_map"]
        simulation.resolve(strict=True).relative_to(root)
        if simulation.suffix.lower() == ".npy":
            simulation.with_suffix(".npz").resolve(strict=True).relative_to(root)
        grid_dir = Path(scratch) / "grid"
        grid_dir.mkdir()
        prepare_density(staging / scene["density"], simulation, grid_dir, sample.get("map_convention"))
        with np.load(grid_dir / "exp.npz") as exp, np.load(grid_dir / "sim.npz") as sim:
            if (any(not np.allclose(exp[k], sim[k], rtol=0, atol=1e-5) for k in ("origin", "voxel_size"))
                    or tuple(exp["canonical_shape_zyx"]) != np.load(grid_dir / "sim.npy", mmap_mode="r").shape[-3:]):
                raise ValueError("The experimental and simulated grids disagree.")
        (staging / "grid").mkdir()
        scene.update(source_map=scene["density"], density="grid/exp.npy", grid="grid/exp.npz")
        for path in ("exp.npy", "exp.npz"):
            (grid_dir / path).rename(staging / "grid" / path)
    shape = np.load(staging / scene["density"], mmap_mode="r", allow_pickle=False).shape
    with np.load(staging / scene["grid"], allow_pickle=False) as grid:
        origin, step = grid["origin"], grid["voxel_size"]
        if (len(shape) != 4 or shape[0] != 1 or ("canonical_shape_zyx" in grid and
                tuple(grid["canonical_shape_zyx"]) != shape[1:]) or step.shape != (3,) or origin.shape != (3,)
                or not np.isfinite(origin).all() or not np.isfinite(step).all() or np.any(step <= 0)):
            raise ValueError(f"Invalid density grid for {experiment}")
    scene.update(collect(sample, prepared, predictions, copy))
    if cif:
        from reference import analyze

        scene["reference"] = copy(cif)
        inputs = predictions / "find/inputs"
        if not inputs.is_dir():
            inputs = predictions / "build/inputs"
        scene["ligands"] = analyze(staging / scene["reference"], inputs, sample_id,
                                   Path(os.environ["LIGANDSEEK_MODELS"]), Path(scratch))
        for ligand in scene["ligands"]:
            if ligand["eligible"] is None:
                scene["warnings"].append(f"Eligibility unknown for {ligand['name']} #{ligand['id']}: {ligand['reason']}")
    for message in scene["warnings"]:
        print(f"Warning: {message}", file=sys.stderr)
    print(f"{len(scene['ligands'])} reference ligands, {len(scene['blobs'])} Find regions, "
          f"{sum(len(p['ranks']) for p in scene['poses'])} ranked poses.", flush=True)
    shutil.copyfile(scripts / "open.py", staging / "open.py")
    (staging / "README.txt").write_text(
        "Keep this directory intact. In a fresh ChimeraX window, use File > Open to open open.py.\n"
        "The script creates visualization.cxs next to this directory, with maps embedded.\n"
        "Move any existing visualization.cxs first. Only run scripts from sources you trust.\n", encoding="utf-8")
    scene["files"] = {p.relative_to(staging).as_posix(): p.stat().st_size for p in sorted(staging.rglob("*")) if p.is_file()}
    (staging / "manifest.json").write_text(json.dumps(scene, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                                          encoding="utf-8")
    if not args.materials_only:
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        env.pop("PYTHONHOME", None)
        # 无桌面节点也可能需要 GLU 才能导入表面模块. 只向子进程提供单个库, 不加载 Classic 的整套依赖.
        try:
            ctypes.CDLL("libGLU.so.1")
        except OSError:
            candidates = [scripts.parent / "ChimeraX/compat/libGLU.so.1"]
            if env.get("LIGANDSEEK_CHIMERA"):
                candidates.append(Path(env["LIGANDSEEK_CHIMERA"]).parent.parent / "lib/libGLU.so.1")
            glu = next((p for p in candidates if p.is_file()), None)
            if glu:
                (Path(scratch) / "libGLU.so.1").symlink_to(glu.resolve())
                env["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None, [scratch, env.get("LD_LIBRARY_PATH")]))
                print(f"Using GLU from {glu}", flush=True)
            else:
                print("System GLU unavailable. If ChimeraX needs libGLU.so.1, see visualization/README.md.",
                      file=sys.stderr)
        print(f"Creating session with {binary}", flush=True)
        mode = [] if args.gui else ["--nogui"]
        subprocess.run([str(binary.absolute()), *mode, "--exit", str(staging / "open.py")],
                       env=env, check=True)
        result = Path(scratch) / session_file.name
        if not result.is_file() or not result.stat().st_size:
            raise RuntimeError("ChimeraX did not save the session. See its output above.")
        os.link(result, session_file)
    staging.rename(materials)
print(f"Materials: {materials}")
if not args.materials_only:
    print(f"Session: {session_file}")
else:
    print("Open visualization/open.py in a fresh ChimeraX window to save the session.")
