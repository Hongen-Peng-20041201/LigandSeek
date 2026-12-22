"""只读输入记录和逐区域决定。L 编号属于用户输入，M 编号仅用于新增的人工身份。"""

import csv
import json
from pathlib import Path


def _name(rows):
    """同一模型身份的多个输入共享一个短标签, 如 L1/L2(EOH)."""
    if not rows:
        return ""
    code = rows[0]["ccd"]
    return "/".join(row["id"] for row in rows) + (f"({code})" if code else "")


# ================================================================================================
def input_table(sample: dict, prepared: Path, run: dict | None) -> tuple[list, dict]:
    """按 raw → prepared → run 两次映射保留原始次序, 包括重复和无效输入.

    - sample: prepared/sample.json 内容. smiles_inputs 记录原文及其指向 identities 的零基下标.
    - run: 为 None 时直接使用 Prepare 身份. 有预测时按实际运行的 identity_inputs 对齐精确字符串.
    - 返回按用户输入顺序排列的 L 编号表和按模型身份索引的输入列表. 同一个模型身份可对应多种原文.
    """
    original = sample["identities"]
    axis = run["sample"]["identities"] if run is not None else original
    normalized = run.get("identity_inputs") if run is not None else None
    if normalized is None:
        # 原始盲推和已知位点实验直接使用 sample.json，没有单独的规范化记录。
        normalized = [{"input_smiles": i["smiles"], "smiles": i["smiles"]} for i in original]
    keys = [row["smiles"] for row in normalized]
    ccd = {item["smiles"]: item.get("ccd_id") or "" for item in axis}
    if ([row["input_smiles"] for row in normalized] != [item["smiles"] for item in original]
            or len(ccd) != len(axis) or {k for k in keys if k} != set(ccd)):
        raise ValueError("Candidate identities or their order disagree between run.json and sample.json")

    record = prepared / "prepare.json"
    if "smiles_inputs" in sample:
        inputs = sample["smiles_inputs"]
        source = "sample.json"
    elif record.is_file():
        record.resolve().relative_to(prepared.resolve())
        inputs = json.loads(record.read_text(encoding="utf-8-sig"))["smiles_inputs"]
        source = "prepare.json"
    else:
        inputs = [{"input_smiles": item["smiles"], "identity_index": n} for n, item in enumerate(original)]
        source = "sample.json"
    # 只有确实保存过原文对应关系时才核对 raw.json. 历史样本的模型字符串不等同于当初输入的原文.
    raw_path = prepared.parent / "raw/raw.json"
    if ("smiles_inputs" in sample or record.is_file()) and raw_path.is_file():
        raw_path.resolve().relative_to(prepared.parent.resolve())
        raw = json.loads(raw_path.read_text(encoding="utf-8-sig"))
        supplied = raw["smiles"]
        if isinstance(supplied, str):
            supplied = [supplied]
        if (str(raw.get("sample_id", sample["sample_id"])).lower() != sample["sample_id"].lower()
                or [item["input_smiles"] for item in inputs] != supplied):
            raise ValueError("Raw sample or SMILES order disagrees with the prepared input")
        source = "raw.json"

    table, aliases = [], {key: [] for key in ccd}
    seen = set()
    for number, item in enumerate(inputs, 1):
        index = item["identity_index"]
        key = None
        if index is not None:
            if type(index) is not int or not 0 <= index < len(original):
                raise ValueError(f"Invalid identity_index for L{number} in {source}")
            seen.add(index)
            key = keys[index]
        row = {"id": f"L{number}", "ccd": ccd.get(key, ""), "smiles": item["input_smiles"],
               "model_smiles": key, "source": source, "valid": key is not None}
        table.append(row)
        if key is not None:
            aliases[key].append(row)
    if len(seen) != len(original):
        raise ValueError("The input table does not account for every prepared identity")
    # 推理会把 identity_index 换到排序后的轴. 按原文和模型字符串核对, 直接比较下标会误拒合法的重排.
    if run and run["sample"].get("smiles_inputs"):
        recorded = [(item["input_smiles"], axis[item["identity_index"]]["smiles"]
                     if item["identity_index"] is not None else None) for item in run["sample"]["smiles_inputs"]]
        if recorded != [(row["smiles"], row["model_smiles"]) for row in table]:
            raise ValueError("Input SMILES or their assigned identities disagree with run.json")
    return table, aliases


def annotate(table, aliases, summaries, blobs, sites, poses, known_site, stereo):
    """沿 (来源, 编号) 对齐模型身份、计划和实际提交, 填写材料中的标签并返回逐项审阅表.

    - table、aliases: input_table 的原文和模型身份映射. 手工加入的身份追加 M 编号.
    - summaries: 每个阶段以 ("blob", blob_id) 或 ("site", site_id) 为键的记录字典.
    - blobs、sites、poses: 原地填写 name 和 label. 每个 pose 沿用请求的世界 XYZ 中心, 单位 Å.
    - known_site: 历史已知位置实验没有 Find 选择. stereo 是本次运行开关, 实际采用的模板来源由评分记录给出.
    - 返回每个区域或中心一行. match_smiles 是自动预测, chosen_smiles 是计划值, build_smiles 仅实际提交才填写.
    - input_smiles 优先列 Match 对应的原文, 其次用 Build 选择. build_input_smiles 仅记录实际提交采用的原文.
    - high_confidence 是 Find 的 selected. 未进入计划候选的微小区域、独立位点和已知位点均为 None.
    - 计划和执行分列. chosen_smiles 保留计划选择, status 只取实际 Build 结果.
    """
    matches, plan = summaries.get("match", {}), summaries.get("plan", {})
    # 同一非立体模型身份可有多个原文. 手工选择用原文定位, 不能把两个立体模板显示成同一个 M 编号.
    choices = {}
    added = 0
    for target, item in plan.items():
        key = item["chosen_smiles"]
        if item["plan_action"] != "dock":
            continue
        text = item.get("manual_input_smiles")
        rows = aliases.get(key, [])
        if text:
            rows = [r for r in rows if r["smiles"] == text]
        if not rows:
            if not key or item.get("selection_source") != "manual":
                raise ValueError(f"Unknown docking identity for {target}")
            rows = [r for r in table if r["source"] == "manual" and r["model_smiles"] == key
                    and (not text or r["smiles"] == text)]
            if not rows:
                added += 1
                rows = [{"id": f"M{added}", "ccd": "", "source": "manual", "valid": True,
                         "smiles": text or key, "model_smiles": key}]
                table.extend(rows)
        choices[target] = rows

    regions = {("blob", b["id"]): b for b in blobs}
    regions.update({("site", s["id"]): s for s in sites})
    models = {(p["kind"], p["id"]): p for p in poses}
    rows = []
    for key in sorted(regions.keys() | plan.keys() | matches.keys()):
        kind, number = key
        region = regions.get(key)
        request = plan.get(key, {})
        result = summaries.get("build", {}).get(key, {})
        # 分步 Build 可以只有 plan.json. chosen_smiles 可能来自人工决定, 不用于还原 Match.
        candidate = matches.get(key, request)
        prediction = candidate.get("predicted_smiles")
        if prediction is not None and prediction not in aliases:
            raise ValueError(f"Unknown Match identity for blob {number}")
        scored = key in matches or prediction is not None or candidate.get("identity_scores") is not None
        match = aliases.get(prediction, [])
        match_name = _name(match) or ("Unassigned" if scored else "")
        action = request.get("plan_action")
        chosen = request.get("chosen_smiles") if action == "dock" else None
        build = choices.get(key, [])
        build_name = _name(build)
        source = request.get("selection_source", "known_site" if known_site else None)
        label = match_name
        if chosen and not prediction:
            label = ("Build " if result else "Plan ") + build_name
        elif chosen and (chosen != prediction or match_name != build_name):
            if source != "manual":
                raise ValueError(f"Different Match and Build identities without a manual decision for blob {number}")
            label += " → " + build_name
        label = f"{number} · {label}" if label else ""
        if region is not None:
            region.update(name=match_name if kind == "blob" else build_name, label=label)
        if key in models:
            models[key].update(name=build_name, label=label, center=request["center_xyz_A"])

        selected = region.get("selected") if region is not None else request.get("selected")
        rows.append({
            "blob_id": number if kind == "blob" else None, "site_id": number if kind == "site" else None,
            "center_xyz_A": region["center"] if region is not None else candidate["center_xyz_A"],
            "high_confidence": None if known_site or kind == "site" else selected,
            "match_id": "/".join(r["id"] for r in match), "match_ccd_id": match[0]["ccd"] if match else "",
            "match_smiles": prediction, "chosen_id": "/".join(r["id"] for r in build), "build_id": "/".join(r["id"] for r in build) if result else "",
            "build_smiles": chosen if result else None, "chosen_smiles": request.get("chosen_smiles"),
            "manual_input_smiles": request.get("manual_input_smiles"), "selection_source": source,
            "plan_action": action, "reason": request.get("reason"), "sampling_seed": request.get("sampling_seed"),
            "stereo": stereo if request else None, "stereo_source": result.get("stereo_source"), "status": result.get("status"),
            "input_smiles": " | ".join(r["smiles"] for r in (match or build)),
            "source": (match or build)[0]["source"] if match or build else "",
            "match_source": "match.json" if key in matches else ("plan.json" if scored else ""),
            "build_input_smiles": (request.get("manual_input_smiles") or " | ".join(r["smiles"] for r in build))
                                  if result and build else "",
        })
    return rows


def write_tsv(path: Path, scene: dict):
    """每个区域一行，空结果也写表头。缺证据的字段为空。"""
    fields = ("blob_id", "site_id", "center_xyz_A", "high_confidence", "match_id", "match_ccd_id", "match_smiles", "chosen_id",
              "build_id", "build_smiles", "chosen_smiles", "manual_input_smiles", "selection_source",
              "plan_action", "reason", "sampling_seed", "stereo", "stereo_source", "status",
              "input_smiles", "source", "match_source", "build_input_smiles")
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(scene["identity_rows"])
