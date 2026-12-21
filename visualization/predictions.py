"""从已完成的推理输出收集 Find 的完整体素区域和 Build 自评前五的构象.

collect 按原 blob_id 连接区域、计划和实际请求. 只读推理文件, 不调用模型或评估程序.
"""

import json
import math
import os
import re
from pathlib import Path
from typing import Callable

import numpy as np

from identity_table import annotate, input_table, write_tsv


def _check_regions(summaries, axis):
    """同一编号必须对应相同空间区域和自动预测。跨阶段比较不依赖行序。"""
    stages = [s for s in ("find", "match", "plan") if s in summaries]
    first = summaries[stages[0]]
    for stage in stages:
        if summaries[stage].keys() != first.keys():
            raise ValueError(f"Region IDs in {stage}.json disagree with {stages[0]}.json")
        for number, item in summaries[stage].items():
            center = item["center_xyz_A"]
            if np.shape(center) != (3,) or not np.isfinite(center).all():
                raise ValueError(f"Invalid center in {stage}.json for blob {number}")
            if any(item.get(k) != first[number].get(k) for k in ("selected", "center_xyz_A")):
                raise ValueError(f"Inconsistent Find region in {stage}.json for blob {number}")
            scores = item.get("identity_scores")
            if scores is not None and len(scores) != len(axis):
                raise ValueError(f"Invalid identity score axis in {stage}.json for blob {number}")
            if stage == "match" and "predicted_smiles" not in item:
                raise ValueError(f"Missing predicted_smiles in match.json for blob {number}")
            if stage == "plan" and "match" in summaries:
                match = summaries["match"][number]
                if any(item.get(k) != match.get(k) for k in ("predicted_smiles", "identity_scores", "foreground_probability")):
                    raise ValueError(f"Match and plan disagree on blob {number}")


def collect(sample: dict, prepared: Path, predictions: Path, copy: Callable[[Path], str]) -> dict:
    """复制可视化需要的预测文件, 返回区域和构象清单.

    输入:
        - sample: prepared/sample.json 的内容. sample_id、receptor_source 和候选身份须与本次运行一致.
        - prepared: 输入目录, 如 9pxm/prepared. 实验图与 Find 共享 ZYX 网格.
        - predictions: 含 run.json 的单次运行目录, 如 9pxm/predictions.
        - copy: 检查源路径并复制文件, 返回相对材料目录的 POSIX 路径.

    输出:
        - masks、blobs: 原始 F2_blobs.npz 路径及逐区域 id、selected. 未进入局部前向的区域为 None.
        - poses: 每个有自评分的位点保留身份名、SDF 路径和最多五对零基 sample_index、sdf_index.
        - identities、identity_rows: 按输入顺序排列的配体表和按 blob_id 排列的审阅表.
        - warnings: 当前运行没有生成的阶段或缺少可评分构象的请求.
    """
    blobs, poses, warnings = [], [], []
    masks = None
    sample_id = sample["sample_id"]
    # 规范化可能合并输入身份. 显示名按运行时身份轴取, 不追踪 run.json 中的历史绝对路径.
    run_path = predictions / "run.json"
    run_path.resolve().relative_to(prepared.parent.resolve())
    run = json.loads(run_path.read_text(encoding="utf-8"))
    if "receptor_source" in run["sample"]:
        same_receptor = run["sample"]["receptor_source"] == sample["receptor_source"]
    else:
        # 早期运行只保存受体相对文件名. 不打开该路径, 只核对其指向当前样本中的受体.
        same_receptor = (os.path.normpath(predictions / run["sample"]["receptor_cif"])
                         == os.path.normpath(prepared / sample["receptor_cif"]))
    if run["sample"]["sample_id"] != sample_id or not same_receptor:
        raise ValueError(f"{run_path} does not match {prepared / 'sample.json'}")
    table, aliases = input_table(sample, prepared, run)
    axis = list(aliases)
    command = run["command"]["command"]
    until = run["command"].get("until")
    known_site = command == "build-only" or (command == "build" and
                 Path(run["command"].get("candidates") or "").name == "known_site.json")
    if command == "infer" and until in ("find", "match", "build"):
        stages = ["find", "match", "plan", "build"]
        if until != "build":
            stages = stages[:stages.index(until) + 1]
            warnings.append(f"Inference stopped after {until}. No Build poses are available.")
    elif command in ("build", "build-only"):
        # 分步运行允许手动带回 Find 和 Match，缺少体素文件不能证明是已知位点。
        stages = ["plan", "build"]
        if not known_site:
            stages += [s for s in ("find", "match") if (predictions / f"{s}.json").is_file()]
        if "find" not in stages:
            warnings.append("This Build run has no Find voxel regions.")
    else:
        raise ValueError(f"Expected an infer or build run in {predictions}")

    summaries = {}
    for stage in ("find", "match", "plan", "build"):
        path = predictions / f"{stage}.json"
        if stage not in stages:
            if path.exists():
                raise ValueError(f"Unexpected {path} for the command recorded in {run_path}")
            continue
        copy(path)
        summary = json.loads(path.read_text(encoding="utf-8"))
        # 早期 build-only 的计划只记录实际请求, 没有身份轴及 plan_action.
        if command == "build-only" and "identity_smiles" not in summary:
            summary["identity_smiles"] = axis
        if summary["sample_id"] != sample_id or summary["identity_smiles"] != axis:
            raise ValueError(f"Sample or candidate identities in {path} disagree with {run_path}")
        key = "results" if stage == "build" else "candidates"
        rows = {row["blob_id"]: row for row in summary[key]}
        if len(rows) != len(summary[key]) or any(type(i) is not int or i < 0 for i in rows):
            raise ValueError(f"Invalid or duplicate blob_id in {path}")
        summaries[stage] = rows
    _check_regions(summaries, axis)

    # 每个完整区域占用拼接体素表的一段. 只有进入局部前向的子集在 find.json 有 selected.
    if "find" in summaries:
        found = summaries["find"]
        path = predictions / "find" / "blobs" / "F2_blobs.npz"
        masks = copy(path)
        with np.load(path, allow_pickle=False) as regions:
            offsets = regions["voxel_offsets"]  # (B+1,), B 为完整区域数.
            voxels = regions["voxel_index_global_zyx"]  # (V,3), 原图 ZYX 整数索引.
            count = len(offsets) - 1
            if (offsets.ndim != 1 or offsets.dtype.kind not in "iu" or count < 0 or offsets[0] != 0
                    or offsets[-1] != len(voxels) or np.any(offsets[1:] <= offsets[:-1])
                    or not np.array_equal(regions["blob_index"], np.arange(count))
                    or not np.array_equal(regions["voxel_count"], np.diff(offsets))):
                raise ValueError(f"Invalid region IDs or voxel offsets in {path}")
        # 旧版直接输入 MRC 时, 与 Find 共用网格的模拟图保留了实际下角点与间距.
        experiment = prepared / sample["experimental_map"]
        matrix = experiment if experiment.suffix.lower() == ".npy" else prepared / sample["simulated_map"]
        geometry = matrix.with_suffix(".npz")
        geometry.resolve().relative_to(prepared.resolve())
        with np.load(geometry, allow_pickle=False) as grid:
            origin, spacing = grid["origin"], grid["voxel_size"]  # (3,), 网格下角点和体素间距, XYZ, Å.
            if "canonical_shape_zyx" in grid:
                shape = grid["canonical_shape_zyx"]
            else:
                matrix.resolve().relative_to(prepared.resolve())
                shape = np.load(matrix, mmap_mode="r", allow_pickle=False).shape[-3:]
        if (voxels.shape != (len(voxels), 3) or voxels.dtype.kind not in "iu"
                or np.any(voxels < 0) or np.any(voxels >= shape) or not found.keys() <= set(range(count))):
            raise ValueError(f"Find regions in {path} disagree with the map grid or find.json")
        for blob_id in range(count):
            start, stop = offsets[blob_id:blob_id + 2]
            center = origin + (voxels[start:stop].mean(axis=0)[::-1] + 0.5) * spacing
            selected = None
            if blob_id in found:
                candidate = found[blob_id]
                selected = candidate["selected"]
                if (type(selected) is not bool or np.shape(candidate["center_xyz_A"]) != (3,)
                        or not np.allclose(center, candidate["center_xyz_A"], rtol=0, atol=1e-4)):
                    raise ValueError(f"Invalid selection or inconsistent Find center for blob {blob_id}")
            blobs.append({"id": blob_id, "selected": selected, "center": center.tolist()})

    if "build" in summaries:
        plan, results = summaries["plan"], summaries["build"]
        if command == "build-only":
            for item in plan.values():
                item.setdefault("plan_action", "dock")
        docked = [i for i, item in plan.items() if item["plan_action"] == "dock"]
        if any(item["plan_action"] not in ("dock", "skip") for item in plan.values()):
            raise ValueError("Unknown docking action in plan.json")
        if set(docked) != results.keys():
            raise ValueError("Docking requests in build.json disagree with plan.json")

        for number, blob_id in enumerate(docked, 1):
            item, result = plan[blob_id], results[blob_id]
            if number != result["docking_rank"] or number != item["planned_docking_rank"]:
                raise ValueError(f"Inconsistent docking rank for blob {blob_id}")
            directory = predictions / "build" / str(blob_id)
            path = directory / "ranking.json"
            copy(path)
            ranking = json.loads(path.read_text(encoding="utf-8"))
            if ranking["pdb_id"] != sample_id.lower() or ranking["source_blob_index"] != blob_id:
                raise ValueError(f"Sample or region mismatch in {path}")

            # 直接按 SDF 物理记录编号. 采样失败时 sample_index 有空缺, 不能用它下标访问 SDF.
            records = []
            if result["status"] not in ("success", "partial", "failed") or (
                    (result["status"] == "failed") != (result["pose_file"] is None)):
                raise ValueError(f"Inconsistent Build status and pose file for blob {blob_id}")
            if result["pose_file"] is not None:
                if result["pose_file"] != f"{blob_id}/poses.sdf":
                    raise ValueError(f"Unexpected pose file for blob {blob_id}")
                sdf = directory / "poses.sdf"
                relative = copy(sdf)
                records = re.split(r"^\$\$\$\$[ \t]*$", sdf.read_text(encoding="utf-8"), flags=re.MULTILINE)
                if records.pop().strip() or not records:
                    raise ValueError(f"Missing or unterminated record in {sdf}")
            metrics = ranking["candidate_metrics"]
            saved = [row for row in metrics if row["sdf_index"] is not None]
            if (len({row["sample_index"] for row in metrics}) != len(metrics)
                    or sorted(row["sdf_index"] for row in saved) != list(range(len(records)))):
                raise ValueError(f"Sample IDs or SDF indices disagree with the saved poses in {directory}")
            for row in saved:
                record = records[row["sdf_index"]]
                # 预测 SDF 中 occurrence_id 是提交给采样器的 blob_id, 与参考配体无关.
                tags = re.findall(r"^>[ \t]*<(sample_index|pdb_id|occurrence_id)>.*\n([^\n]+)$", record, flags=re.MULTILINE)
                expected = {"sample_index": str(row["sample_index"]), "pdb_id": sample_id.lower(), "occurrence_id": str(blob_id)}
                if dict(tags) != expected or len(tags) != len(expected) or "\nM  END" not in record:
                    raise ValueError(f"Invalid SDF record {row['sdf_index']} in {sdf}")

            # 与 Build 相同, 只按模型自评分降序排列, 同分时选较小的原采样编号.
            scored = [row for row in metrics if row["self_ranking"] is not None]
            if any(row["sdf_index"] is None or not math.isfinite(row["self_ranking"]) for row in scored):
                raise ValueError(f"Invalid self-ranking or missing SDF index in {path}")
            scored.sort(key=lambda row: (-row["self_ranking"], row["sample_index"]))
            top = scored[0]["sample_index"] if scored else None
            if top != ranking["top1_sample_index"] or top != result["top1_sample_index"]:
                raise ValueError(f"Self-ranking disagrees with the recorded top pose for blob {blob_id}")
            if not scored:
                warnings.append(f"Blob {blob_id} has no scored poses ({result['status']}).")
                continue
            if len(scored) < 5:
                warnings.append(f"Blob {blob_id} has only {len(scored)} of 5 ranked poses.")
            ranks = [{"sample_index": row["sample_index"], "sdf_index": row["sdf_index"]} for row in scored[:5]]
            poses.append({"id": blob_id, "sdf": relative, "ranks": ranks})

    rows = annotate(table, aliases, summaries, blobs, poses, known_site)
    return {"blobs": blobs, "masks": masks, "poses": poses, "warnings": warnings,
            "identities": table, "identity_rows": rows, "known_site": known_site}
