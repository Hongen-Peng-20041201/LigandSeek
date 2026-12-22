"""从已完成的推理输出收集 Find 的完整体素区域和 Build 自评前五的构象.

collect 按 (来源, 编号) 连接区域、计划和实际请求. 手工中心与 Find 即使同号也互相独立.
只读本次指定的材料, 不调用模型或评估程序.
"""

import json
import math
import os
import re
from pathlib import Path
from typing import Callable

import numpy as np

from identity_table import annotate, input_table


def _check_regions(summaries, axis):
    """逐个核对同一 Find 区域的几何和预测. 独立中心只出现在计划和构象记录中."""
    stages = [s for s in ("find", "match", "plan") if s in summaries]
    first = {k: row for k, row in summaries[stages[0]].items() if k[0] == "blob"}
    for stage in stages:
        if {k for k in summaries[stage] if k[0] == "blob"} != first.keys():
            raise ValueError(f"Region IDs in {stage}.json disagree with {stages[0]}.json")
        for key, item in summaries[stage].items():
            kind, number = key
            center = item["center_xyz_A"]
            if np.shape(center) != (3,) or not np.isfinite(center).all():
                raise ValueError(f"Invalid center in {stage}.json for {kind} {number}")
            if kind == "site":
                continue
            if any(item.get(k) != first[key].get(k) for k in ("selected", "center_xyz_A")):
                raise ValueError(f"Inconsistent Find region in {stage}.json for blob {number}")
            scores = item.get("identity_scores")
            if scores is not None and len(scores) != len(axis):
                raise ValueError(f"Invalid identity score axis in {stage}.json for blob {number}")
            if stage == "match" and "predicted_smiles" not in item:
                raise ValueError(f"Missing predicted_smiles in match.json for blob {number}")
            if stage == "plan" and "match" in summaries:
                match = summaries["match"][key]
                if any(item.get(k) != match.get(k) for k in ("predicted_smiles", "identity_scores", "foreground_probability")):
                    raise ValueError(f"Match and plan disagree on blob {number}")


# ================================================================================================
def collect(sample: dict, prepared: Path, predictions: Path | None, copy: Callable[[Path], str],
            regions: Path | None, grid: tuple) -> dict:
    """复制可视化需要的预测文件, 返回区域和构象清单.

    输入:
        - sample: prepared/sample.json 的内容. sample_id、receptor_source 和候选身份须与本次运行一致.
        - prepared: 输入目录, 如 9pxm/prepared. 实验图与 Find 共享 ZYX 网格.
        - predictions: 当前 Infer、Plan 或 Build 的运行目录. 只有 Prepare 时为 None.
        - regions: 分步 Plan 或 Build 实际使用的上游 Infer 目录, 如 task/predictions. 未指定时只读本次运行目录.
        - grid: 已校验的实验网格. 三项依次为下角点 XYZ Å、间距 XYZ Å 和形状 ZYX, 各长 3.
        - copy: 检查源路径并复制文件, 返回相对材料目录的 POSIX 路径.

    输出:
        - masks、blobs: 原始 F2_blobs.npz 路径及逐区域 id、selected. 未进入局部前向的区域为 None.
        - sites: 用户独立指定的 XYZ 中心列表, 单位 Å. id 在这份计划内从 0 编号, 不索引体素.
        - poses: 每项以 kind 和 id 区分 blob 和 site, 保留身份名、SDF 路径和最多五对零基 sample_index、sdf_index.
        - identities、identity_rows: 按输入顺序排列的配体表和逐区域、逐位点的审阅表.
        - warnings: 当前运行没有生成的阶段或缺少可评分构象的请求.
    """
    blobs, poses, warnings = [], [], []
    masks = None
    sample_id = sample["sample_id"]
    if predictions is None:
        table, _ = input_table(sample, prepared, None)
        return {"blobs": [], "sites": [], "masks": None, "poses": [], "warnings": [],
                "identities": table, "identity_rows": [], "known_site": False}
    # 规范化可能合并输入身份. 显示名按运行时身份轴取, 不追踪 run.json 中的历史绝对路径.
    run_path = predictions / "run.json"
    run_path.resolve(strict=True).relative_to(predictions)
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
    region_axis = axis
    command = run["command"]["command"]
    until = run["command"].get("until")
    known_site = command == "build-only" or (command == "build" and
                 Path(run["command"].get("candidates") or "").name == "known_site.json")
    if command == "infer" and until in ("find", "match", "build"):
        if regions:
            raise ValueError("--regions is only for a separate Plan or Build run.")
        stages = ["find", "match", "plan", "build"]
        if until != "build":
            stages = stages[:stages.index(until) + 1]
            warnings.append(f"Inference stopped after {until}. No Build poses are available.")
    elif command in ("plan", "build", "build-only"):
        stages = ["plan"] if command == "plan" else ["plan", "build"]
        if regions:
            # 按实际消费的候选文件决定是否带回 Match. 只读取名称, 不追踪 run.json 里原机器上的路径.
            upstream = Path(run["command"].get("candidates") or "").name
            if upstream not in ("find.json", "match.json"):
                raise ValueError("This run did not use Find or Match candidates. Omit --regions.")
            source = regions / "run.json"
            source.resolve(strict=True).relative_to(regions)
            prior = json.loads(source.read_text(encoding="utf-8"))
            if (prior["command"]["command"] != "infer" or prior["sample"]["sample_id"] != sample_id
                    or prior["sample"].get("receptor_source") != run["sample"].get("receptor_source")):
                raise ValueError(f"Not the original Infer run for this sample: {source}")
            # 例如原 8PQV 按输入顺序给出三列, 新 Plan 按字符串升序. 只对齐列, 保留模型明确给出的身份.
            _, original_aliases = input_table(sample, prepared, prior)
            region_axis = list(original_aliases)
            if original_aliases.keys() != aliases.keys():
                raise ValueError("The original and current runs have different model identities.")
            stages += ["find", "match"] if upstream == "match.json" else ["find"]
        elif not known_site:
            stages += [s for s in ("find", "match") if (predictions / f"{s}.json").is_file()]
    else:
        raise ValueError(f"Expected an Infer, Plan or Build run in {predictions}")

    origin_run = regions or predictions
    summaries = {}
    for stage in ("find", "match", "plan", "build"):
        path = (origin_run if stage in ("find", "match") else predictions) / f"{stage}.json"
        if stage not in stages:
            if (predictions / f"{stage}.json").exists():
                raise ValueError(f"Unexpected {stage}.json for the command recorded in {run_path}")
            continue
        copy(path)
        summary = json.loads(path.read_text(encoding="utf-8"))
        # 早期 build-only 的计划只记录实际请求, 没有身份轴及 plan_action.
        if command == "build-only" and "identity_smiles" not in summary:
            summary["identity_smiles"] = axis
        columns = region_axis if stage in ("find", "match") else axis
        if summary["sample_id"] != sample_id or summary["identity_smiles"] != columns:
            raise ValueError(f"Sample or candidate identities in {path} disagree with {run_path}")
        # Blob 0 与 Site 0 各有独立的请求、种子和姿态. 仅 Find 和 Match 的编号可以索引体素.
        rows = {}
        for row in summary["results" if stage == "build" else "candidates"]:
            if ("site_id" in row) == ("blob_id" in row) or ("site_id" in row and stage in ("find", "match")):
                raise ValueError(f"Expected a single region or site identifier in {path}")
            kind = "site" if "site_id" in row else "blob"
            number = row[f"{kind}_id"]
            if type(number) is not int or number < 0 or (kind, number) in rows:
                raise ValueError(f"Invalid or duplicate {kind}_id in {path}")
            if columns != axis and row.get("identity_scores") is not None:
                scores = dict(zip(columns, row["identity_scores"], strict=True))
                row["identity_scores"] = [scores[text] for text in axis]
            rows[kind, number] = row
        summaries[stage] = rows
    _check_regions(summaries, axis)
    plan = summaries.get("plan", {})
    if command == "build-only":
        for item in plan.values():
            item.setdefault("plan_action", "dock")
    if any(item["plan_action"] not in ("dock", "skip") for item in plan.values()):
        raise ValueError("Unknown docking action in plan.json")
    if "find" not in summaries and not known_site and any(kind == "blob" for kind, _ in plan):
        warnings.append("No Find voxel regions. Use --regions with the original Infer directory to include them.")
    sites = [{"id": number, "center": item["center_xyz_A"]} for (kind, number), item in plan.items() if kind == "site"]

    # 每个完整区域占用拼接体素表的一段. 只有进入局部前向的子集在 find.json 有 selected.
    if "find" in summaries:
        found = {number: row for (_, number), row in summaries["find"].items()}
        path = origin_run / "find" / "blobs" / "F2_blobs.npz"
        masks = copy(path)
        with np.load(path, allow_pickle=False) as archive:
            offsets = archive["voxel_offsets"]  # (B+1,), B 为完整区域数.
            voxels = archive["voxel_index_global_zyx"]  # (V,3), 原图 ZYX 整数索引.
            count = len(offsets) - 1
            if (offsets.ndim != 1 or offsets.dtype.kind not in "iu" or count < 0 or offsets[0] != 0
                    or offsets[-1] != len(voxels) or np.any(offsets[1:] <= offsets[:-1])
                    or not np.array_equal(archive["blob_index"], np.arange(count))
                    or not np.array_equal(archive["voxel_count"], np.diff(offsets))):
                raise ValueError(f"Invalid region IDs or voxel offsets in {path}")
        origin, spacing, shape = grid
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
            # 历史 Find 从局部框反解原点. 用户回填中心时沿用其完整精度, 只有未进局部前向的区域用全图计算值.
            blobs.append({"id": blob_id, "selected": selected,
                          "center": found[blob_id]["center_xyz_A"] if blob_id in found else center.tolist()})

    if "build" in summaries:
        results = summaries["build"]
        docked = [i for i, item in plan.items() if item["plan_action"] == "dock"]
        if set(docked) != results.keys():
            raise ValueError("Docking requests in build.json disagree with plan.json")

        for rank, key in enumerate(docked, 1):
            kind, number = key
            item, result = plan[key], results[key]
            if rank != result["docking_rank"] or rank != item["planned_docking_rank"]:
                raise ValueError(f"Inconsistent docking rank for {kind} {number}")
            directory = predictions / "build" / (f"site_{number}" if kind == "site" else str(number))
            path = directory / "ranking.json"
            copy(path)
            ranking = json.loads(path.read_text(encoding="utf-8"))
            source_id = "site_id" if kind == "site" else "source_blob_index"
            if (ranking["pdb_id"] != sample_id.lower() or ranking.get(source_id) != number
                    or ("source_blob_index" in ranking) == ("site_id" in ranking)):
                raise ValueError(f"Sample or region mismatch in {path}")
            result["stereo_source"] = ranking.get("stereo_source")

            # 直接按 SDF 物理记录编号. 采样失败时 sample_index 有空缺, 不能用它下标访问 SDF.
            records = []
            if result["status"] not in ("success", "partial", "failed") or (
                    (result["status"] == "failed") != (result["pose_file"] is None)):
                raise ValueError(f"Inconsistent Build status and pose file for {kind} {number}")
            if result["pose_file"] is not None:
                if result["pose_file"] != f"{directory.name}/poses.sdf":
                    raise ValueError(f"Unexpected pose file for {kind} {number}")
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
                # 采样器沿用 occurrence_id 保存这个请求的整数编号. 其来源由当前目录和 ranking.json 确定.
                tags = re.findall(r"^>[ \t]*<(sample_index|pdb_id|occurrence_id)>.*\n([^\n]+)$", record, flags=re.MULTILINE)
                expected = {"sample_index": str(row["sample_index"]), "pdb_id": sample_id.lower(), "occurrence_id": str(number)}
                if dict(tags) != expected or len(tags) != len(expected) or "\nM  END" not in record:
                    raise ValueError(f"Invalid SDF record {row['sdf_index']} in {sdf}")

            # 与 Build 相同, 只按模型自评分降序排列, 同分时选较小的原采样编号.
            scored = [row for row in metrics if row["self_ranking"] is not None]
            if any(row["sdf_index"] is None or not math.isfinite(row["self_ranking"]) for row in scored):
                raise ValueError(f"Invalid self-ranking or missing SDF index in {path}")
            scored.sort(key=lambda row: (-row["self_ranking"], row["sample_index"]))
            top = scored[0]["sample_index"] if scored else None
            if top != ranking["top1_sample_index"] or top != result["top1_sample_index"]:
                raise ValueError(f"Self-ranking disagrees with the recorded top pose for {kind} {number}")
            if not scored:
                warnings.append(f"{kind.title()} {number} has no scored poses ({result['status']}).")
                continue
            if len(scored) < 5:
                warnings.append(f"{kind.title()} {number} has only {len(scored)} of 5 ranked poses.")
            ranks = [{"sample_index": row["sample_index"], "sdf_index": row["sdf_index"]} for row in scored[:5]]
            poses.append({"kind": kind, "id": number, "sdf": relative, "ranks": ranks})

    rows = annotate(table, aliases, summaries, blobs, sites, poses, known_site, run["command"].get("stereo"))
    return {"blobs": blobs, "sites": sites, "masks": masks, "poses": poses, "warnings": warnings,
            "identities": table, "identity_rows": rows, "known_site": known_site}
