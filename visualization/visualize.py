"""把单次运行的结构、实验图和预测复制到可移植目录. 不在推理目录内写文件."""

import argparse
import json
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import numpy as np

from identity_table import write_tsv
from predictions import collect


parser = argparse.ArgumentParser(description="Export a portable folder for ChimeraX.")
parser.add_argument("sample", type=Path, help="Task directory containing prepared/sample.json")
parser.add_argument("--predictions", type=Path, help="Infer, Plan or Build directory containing run.json")
parser.add_argument("--regions", type=Path, help="Original Infer directory used by this Plan or Build")
args = parser.parse_args()
root = args.sample.resolve(strict=True)
scripts = Path(__file__).resolve().parent
materials = root / "visualization"
if os.path.lexists(materials):
    parser.error(f"Move the previous visualization directory before exporting again: {materials}")

prepared = root / "prepared"
if not (prepared / "sample.json").is_file():
    parser.error(f"Missing {prepared / 'sample.json'}. Run Prepare first.")
# 只有默认目录不存在时才进入纯 Prepare 场景. 已有目录中断或用户显式指定了错误路径应直接指出.
predictions = args.predictions.resolve() if args.predictions else root / "predictions"
if not args.predictions and not os.path.lexists(predictions):
    predictions = None
regions = args.regions.resolve() if args.regions else None
for directory in (predictions, regions):
    if directory is not None and not (directory / "run.json").is_file():
        parser.error(f"Missing {directory / 'run.json'}. Select a completed run.")
if regions and (predictions is None or regions == predictions):
    parser.error("--regions requires a separate Plan or Build run.")

references = root / "reference"
cif = references / "reference.cif"
if not cif.is_file():
    choices = sorted(p for p in references.glob("*") if p.name.lower().endswith((".cif", ".mmcif", ".cif.gz", ".mmcif.gz")))
    if len(choices) > 1:
        parser.error("Ambiguous reference structures. Name the intended one reference/reference.cif.")
    cif = choices[0] if choices else None


def copy(path: Path) -> str:
    """复制指定来源的单个文件, 返回相对清单的 POSIX 路径. 只读取用户指定的目录或本样本的材料."""
    # 独立的运行目录可能位于样本外, 也可能同名. 固定两份输出在材料目录内的名称, 不把原绝对路径带到桌面端.
    path = Path(os.path.abspath(path))
    for source, prefix in ((prepared, "prepared"), (references, "reference"), (root / "raw", "raw"),
                           (regions, "regions"), (predictions, "predictions")):
        if source is not None and path.is_relative_to(source):
            path.resolve(strict=True).relative_to(source)
            relative = Path(prefix) / path.relative_to(source)
            break
    else:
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
    scene.update(collect(sample, prepared, predictions, copy, regions, (origin, step, shape[1:])))
    if cif:
        from reference import analyze

        scene["reference"] = copy(cif)
        # 只完成 Prepare 时没有模型缓存. analyze 在本次临时目录内重建参考资格所需的受体和网格.
        inputs = (regions or predictions or Path(scratch)) / "find/inputs"
        if predictions and not inputs.is_dir():
            inputs = predictions / "build/inputs"
        # 历史包可能未保留模型输入缓存. 实验图优先复用本次已转换到 Find 网格的 NPY.
        assets = {**sample, "receptor_cif": staging / scene["receptor"], "experimental_map": staging / scene["density"],
                  "simulated_map": prepared / sample["simulated_map"] if experiment.suffix.lower() == ".npy"
                                   else grid_dir / "sim.npy"}
        scene["ligands"] = analyze(staging / scene["reference"], inputs, assets,
                                   Path(os.environ["LIGANDSEEK_MODELS"]), Path(scratch))
        for ligand in scene["ligands"]:
            if ligand["eligible"] is None:
                scene["warnings"].append(f"Eligibility unknown for {ligand['name']} #{ligand['id']}: {ligand['reason']}")
    for message in scene["warnings"]:
        print(f"Warning: {message}", file=sys.stderr)
    print(f"{len(scene['ligands'])} reference ligands, {len(scene['blobs'])} Find regions, "
          f"{sum(len(p['ranks']) for p in scene['poses'])} ranked poses.", flush=True)
    for script in ("open.py", "bench.py"):
        shutil.copyfile(scripts / script, staging / script)
    write_tsv(staging / "ligand_identities.tsv", scene)
    (staging / "README.txt").write_text(
        "Copy this entire folder to your computer. In a fresh ChimeraX window, choose File > Open and select open.py.\n"
        "Only open scripts you trust. Each launch rebuilds the view from these files.\n"
        "Keep bench.py beside open.py. Toggle Match labels and Find blobs independently when available.\n"
        "Use File > Save for an optional snapshot. Open open.py for the interactive table.\n", encoding="utf-8")
    scene["files"] = {p.relative_to(staging).as_posix(): p.stat().st_size for p in sorted(staging.rglob("*")) if p.is_file()}
    (staging / "manifest.json").write_text(json.dumps(scene, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                                          encoding="utf-8")
    staging.rename(materials)
print(f"Materials: {materials}")
print("Copy the whole visualization folder to your computer and open open.py in ChimeraX.")
