"""只读输入记录和逐区域决定。L 编号属于用户输入，M 编号仅用于新增的人工身份。"""

import csv
import json
from pathlib import Path


def input_table(sample: dict, prepared: Path, run: dict) -> tuple[list, dict]:
    """按 raw → prepared → run 两次映射保留原始次序，包括重复和无效输入。"""
    original = sample["identities"]
    axis = run["sample"]["identities"]
    normalized = run.get("identity_inputs")
    if normalized is None:
        # 原始盲推和已知位点实验直接使用 sample.json，没有单独的规范化记录。
        normalized = [{"input_smiles": i["smiles"], "smiles": i["smiles"]} for i in original]
    keys = [row["smiles"] for row in normalized]
    ccd = {item["smiles"]: item.get("ccd_id") or "" for item in axis}
    if ([row["input_smiles"] for row in normalized] != [item["smiles"] for item in original]
            or len(ccd) != len(axis) or {k for k in keys if k} != set(ccd)):
        raise ValueError("Candidate identities or their order disagree between run.json and sample.json")

    source = "sample.json"
    inputs = [{"input_smiles": item["smiles"], "identity_index": n} for n, item in enumerate(original)]
    record = prepared / "prepare.json"
    if "smiles_inputs" in sample:
        inputs = sample["smiles_inputs"]
        source = "sample.json"
    if record.is_file():
        record.resolve().relative_to(prepared.resolve())
        inputs = json.loads(record.read_text(encoding="utf-8-sig"))["smiles_inputs"]
        source = "raw.json"
        # 只核对样本内的原件。移动后的材料不追踪 prepare.json 中的绝对路径。
        raw_path = prepared.parent / "raw/raw.json"
        if raw_path.is_file():
            raw_path.resolve().relative_to(prepared.parent.resolve())
            raw = json.loads(raw_path.read_text(encoding="utf-8-sig"))
            supplied = raw["smiles"]
            if isinstance(supplied, str):
                supplied = [supplied]
            if (str(raw.get("sample_id", sample["sample_id"])).lower() != sample["sample_id"].lower()
                    or [item["input_smiles"] for item in inputs] != supplied):
                raise ValueError("Raw sample or SMILES order disagrees with prepare.json")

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
               "source": source, "valid": key is not None}
        table.append(row)
        if key is not None:
            aliases[key].append(row)
    if len(seen) != len(original):
        raise ValueError("prepare.json does not account for every prepared identity")
    return table, aliases


def _name(rows):
    if not rows:
        return ""
    code = rows[0]["ccd"]
    return "/".join(row["id"] for row in rows) + (f"({code})" if code else "")


def annotate(table, aliases, summaries, blobs, poses, known_site):
    """将原始输入、Match 身份和实际 docking 请求连接到同一 blob_id。"""
    matches, plan = summaries.get("match", {}), summaries.get("plan", {})
    # 按计划顺序给新增身份编号。同一规范身份重复使用同一编号。
    manual = {}
    for item in plan.values():
        key = item["chosen_smiles"]
        if item["plan_action"] == "dock" and key not in aliases:
            if not key or item.get("selection_source") != "manual":
                raise ValueError(f"Unknown docking identity for blob {item['blob_id']}")
            if key not in manual:
                row = {"id": f"M{len(manual) + 1}", "ccd": "", "source": "manual", "valid": True,
                       "smiles": item.get("manual_input_smiles") or key}
                manual[key] = [row]
                table.append(row)

    regions = {b["id"]: b for b in blobs}
    models = {p["id"]: p for p in poses}
    rows = []
    for number in sorted(regions.keys() | plan.keys() | matches.keys()):
        region = regions.get(number)
        request = plan.get(number, {})
        # 分步 Build 可以只有 plan.json。不能把 chosen_smiles 当成 Match 的预测。
        candidate = matches.get(number, request)
        prediction = candidate.get("predicted_smiles")
        if prediction is not None and prediction not in aliases:
            raise ValueError(f"Unknown Match identity for blob {number}")
        scored = number in matches or prediction is not None or candidate.get("identity_scores") is not None
        match = aliases.get(prediction, [])
        match_name = _name(match) or ("Unassigned" if scored else "")
        action = request.get("plan_action")
        chosen = request.get("chosen_smiles") if action == "dock" else None
        build = aliases.get(chosen) or manual.get(chosen, [])
        build_name = _name(build)
        source = request.get("selection_source", "known_site" if known_site else "")
        label = match_name
        if chosen and not prediction:
            label = "Build " + build_name
        elif chosen and chosen != prediction:
            if source != "manual":
                raise ValueError(f"Different Match and Build identities without a manual decision for blob {number}")
            label += " → " + build_name
        label = f"{number} · {label}" if label else ""
        if region is not None:
            region.update(name=match_name, label=label)
        if number in models:
            models[number].update(name=build_name, label=label, center=request["center_xyz_A"])

        selected = region["selected"] if region is not None else request.get("selected")
        rows.append({
            "blob_id": number, "high_confidence": None if known_site else selected,
            "match_id": "/".join(r["id"] for r in match), "match_ccd_id": match[0]["ccd"] if match else "",
            "match_smiles": prediction, "build_id": "/".join(r["id"] for r in build),
            "build_smiles": chosen, "selection_source": source, "plan_action": action,
            "input_smiles": " | ".join(r["smiles"] for r in (match or build)),
            "source": (match or build)[0]["source"] if match or build else "",
            "match_source": "match.json" if number in matches else ("plan.json" if scored else ""),
            "build_input_smiles": (request.get("manual_input_smiles") or " | ".join(r["smiles"] for r in build))
                                  if build else "",
        })
    return rows


def write_tsv(path: Path, scene: dict):
    """每个区域一行，空结果也写表头。缺证据的字段为空。"""
    fields = ("blob_id", "high_confidence", "match_id", "match_ccd_id", "match_smiles", "build_id",
              "build_smiles", "selection_source", "plan_action", "input_smiles", "source",
              "match_source", "build_input_smiles")
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(scene["identity_rows"])
