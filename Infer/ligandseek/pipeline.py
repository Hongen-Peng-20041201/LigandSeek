"""按单样本交接 Find、Match、对接计划与 Build 结果. run_sample 是发布包的 Python 入口.

run.json 记录解析后的输入与选项. find.json、match.json 和 plan.json 保存同一样本的全部可考察 blob.
build.json 保存实际提交的请求及姿态索引. 预测文件通过 sample_id、区域 blob_id 或独立位点 site_id 和精确 SMILES 轴连接.
"""

from collections import defaultdict
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from . import DEFAULT_BUILD_SEED, progress
from .identity import arrange_identities
from .runtime import execute
from .selection import matched_smiles, plan_docking


def read_json(path: Path) -> dict | list:
    """读取 path 指定的 UTF-8 JSON. 返回单样本、候选或参考字典, 人工决定则返回含独立 XYZ 或 blob 编号的列表, 如 [{"blob_id": 17, "action": "skip"}]."""
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_json(path: Path, payload: dict) -> None:
    """把单个阶段的 payload 字典写入 path, 如 match.json 保存 sample_id、身份轴、seed 与逐 blob 预测. UTF-8 JSON 保留空值, 临时文件只在写入完成后改为正式文件名."""
    data = json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2)
    partial = path.with_suffix(".partial")
    partial.write_text(data + "\n", encoding="utf-8")
    partial.replace(path)


# ================================================================================================
def run_sample(
    sample: Path, output: Path, *, command: str = "infer", models: Path | None = None,
    candidates: Path | None = None, until: str = "build", scope: str = "wide",
    k: int | None = None, foreground_threshold: float | None = None, decisions: Path | None = None,
    reference: Path | None = None, find_seed: int = 0, match_seed: int = 0, build_seed: int = DEFAULT_BUILD_SEED,
    seed: int | None = None, stereo: bool = True,
) -> None:
    """
    ***总入口***
    在 output 保存一个样本的阶段文件. output 必须是新目录, 已有目录原样保留并抛出 FileExistsError. 成功写出所选阶段后返回 None.

    输入:
        - sample: Path, 单样本 JSON. sample_id 标识样本与受体条件, 如 "demo-ca2". 样本字段见 Infer/README.md.
            - experimental_map: 实验密度图路径, 体素按 ZYX 编号.
            - receptor_cif: 含所选受体的 mmCIF, 世界坐标单位 Å. prepare_inputs 提取受体原子, 也可读取含配体的完整复合物.
            - simulated_map: 相同受体在实验网格上的模拟密度路径.
            - map_convention: MRC 原点约定, 默认 mrc. NPY 和配套 NPZ 沿用已保存的几何.
            - identities: 候选身份列表. 精确 prepared SMILES 相同的输入共享身份下标. 每种身份可带 type_tag 和 SMI-TED embedding 文件路径.
            - smiles_inputs: 可选的原始输入列表, 按用户输入顺序保存原文与模型身份的对应关系.
                - input_smiles: 用户原文, 如 "OCC", 保留显式立体信息供 Build 评分.
                - identity_index: identities 的零基下标, 如指向 "CCO" 的位置. 无对应身份时为 None.
        - seed: 指定后覆盖各阶段基础种子, 每个请求独立重置. 人工决定的 seed 优先.
        - stereo: 允许使用用户明确给出的立体标记参与原始评分, 不干预采样.
        - output: Path, 本次运行独占的结果目录, 如 Path("reviewed").
        - command: infer 从实验图开始; plan 和 build 可从 candidates 指定的预测继续, 省略时仅处理 XYZ 位点.
        - models: Path 或 None, 冻结模型的本地资产根. 制定计划时可省略.
        - candidates: 之前的历史记录. Path 或 None, 同一样本的 find.json 或 match.json. 读取旧得分时按文件内 identity_smiles 解释原下标, 再按本样本的身份顺序排列.
        - until: infer 的最后阶段, 取 find、match 或 build.
        - scope: 自动选择范围, 如 wide 按已知小分子类别筛选.
        - k: 每样本的非负整数请求上限, None 为不限.
        - foreground_threshold: 可选前景概率下限, None 关闭.
        - decisions: Path 或 None, 人工选择列表. 一条 blob_id 决定干预一个区域, 不带 blob_id 的项以 center_xyz_A 和 smiles 指定独立位点.
        - reference: Path 或 None, narrow 可选的参考身份类别、实例资格与归属.
        - find_seed: Find 种子, 如 7.
        - match_seed: Match 种子, 如 11.
        - build_seed: Build 基础种子, 默认 43200000. decisions 可覆盖单个区域的种子.

    输出文件:
        - run.json: 运行参数和输入次序, JSON 字典.
            - sample: 已解析绝对路径的样本. identities 按模型字符串升序去重, smiles_inputs 保持原始顺序, 其中的下标指向排序后的位置.
            - command: 本次命令、六个路径及上述科学选项, 包括 stereo 和各阶段的种子.
            - identity_inputs: 按读入 sample.json 时的 identities 顺序记录每个准备好的字符串. input_smiles 与 smiles 均为该字符串. 查用户原文使用 sample.smiles_inputs.
        - find.json: 字典, sample_id、identity_smiles、seed 和 candidates. 每个候选的定位字段见 stages.find.
        - match.json: 与 Find 共用样本和区域编号, candidates 增加前景概率、身份得分和 predicted_smiles.
        - plan.json: 样本标识、身份轴、scope、k、seed、foreground_threshold 和全部 candidates, 选择字段见 plan_docking.
        - build.json: 样本标识、身份轴及实际提交的 results, 单请求的姿态文件与排名见 stages.build.
    """
    # ———————————————————————— 整理输入与 override ——————————————————————
    if command == "infer":
        progress.stage("Find")
    sample_data = read_json(sample)
    # sample_data 读取 sample.json 中的路径并保存
    for field in ("experimental_map", "receptor_cif", "simulated_map"):
        sample_data[field] = str((sample.parent / sample_data[field]).resolve())
    for identity in sample_data["identities"]:
        if identity.get("embedding") is not None:
            identity["embedding"] = str((sample.parent / identity["embedding"]).resolve())
    overrides = read_json(decisions) if decisions else []

    if seed is not None:
        find_seed = match_seed = build_seed = seed
    seeds = [find_seed, match_seed, build_seed] + [item["seed"] for item in overrides if "seed" in item]
    if any(type(value) is not int or not 0 <= value < 2**32 for value in seeds):
        raise ValueError("Seeds must be integers from 0 to 4294967295.")

    # ———————————————————————— 检查错误 ————————————————————————
    # 排除同一 Blob 的多条相互覆盖的决定.
    numbers = [item["blob_id"] for item in overrides if "blob_id" in item]
    if len(numbers) != len(set(numbers)):
        raise ValueError("Duplicate blob_id in decisions.json. Use independent XYZ sites for repeated docking.")
    # Site 只能有一个世界坐标和一个配体.
    for item in overrides:
        if "blob_id" in item and "center_xyz_A" not in item:
            continue
        xyz = item.get("center_xyz_A", [])
        if ("blob_id" in item or item.get("action", "dock") != "dock" or not item.get("smiles", "").strip()
                or len(xyz) != 3 or not all(type(v) in (int, float) and math.isfinite(v) for v in xyz)):
            raise ValueError("Give each independent docking site a center_xyz_A triplet and a SMILES, without blob_id.")
    # 没有候选文件时, 分步入口只接受独立位点. 
    previous = read_json(candidates) if candidates is not None else None
    if command != "infer" and previous is None and (numbers or not overrides):
        raise ValueError("Supply --candidates for Blob decisions, or give independent XYZ sites.")
    if previous is not None and previous.get("sample_id", sample_data["sample_id"]) != sample_data["sample_id"]:
        raise ValueError("Candidates and prepared inputs belong to different samples.")
    if previous is not None and set(numbers) - {row["blob_id"] for row in previous["candidates"]}:
        raise ValueError("A blob_id is absent from the supplied candidates. Use its XYZ center instead.")
    truth = read_json(reference) if scope == "narrow" and reference else None # 只有在 "narrow" 范围内才会使用GT信息过滤; 提供 truth.assignments: blob_id ——> occurrence_id、occurrence 的 eligible 判断

    # ———————————————————————— 准备 SMILES ————————————————————————
    original_inputs = arrange_identities(sample_data, overrides, previous)
    # 打 SMILES 的 "type_tag"
    if models is not None and any(i.get("type_tag") is None for i in sample_data["identities"]):
        # 只传候选身份. 化学解释器从公共组分与 SMILES 得到同序类别, 识别不了的身份保持 None.
        env = os.environ.copy()
        ada = models.resolve() / "libraries/AdaLigand/Data_Preprocessing/Ori_Data"
        env["PYTHONPATH"] = os.pathsep.join([str(ada), *filter(None, [env.get("PYTHONPATH")])])
        python = env.get("LIGANDSEEK_PREPARE_PYTHON", sys.executable)
        types = subprocess.run([python, "-B", Path(__file__).with_name("chemical_types.py")], input=json.dumps(sample_data["identities"]),
                               text=True, stdout=subprocess.PIPE, env=env, check=True)
        for identity, tag in zip(sample_data["identities"], json.loads(types.stdout)):
            identity["type_tag"] = tag
    # (I,), I 个不同的精确模型字符串按升序排列. Find、Match、plan、Build 的 identity_smiles 保持这一顺序.
    smiles = [entry["smiles"] for entry in sample_data["identities"]]
    header = {"sample_id": sample_data["sample_id"], "identity_smiles": smiles}

    # ———————————————————————— 准备开始推理 ————————————————————————
    # 保存用户提供的样本来源, 以及实际命令参数.
    # 只在新目录写入 run.json 和阶段结果. 复跑时请另选目录.
    output.mkdir(parents=True, exist_ok=False)
    output = output.resolve()
    paths = {"sample": sample, "output": output, "models": models, "candidates": candidates,
             "decisions": decisions, "reference": reference}
    options = {"command": command, "until": until, "seed": seed, "stereo": stereo, "k": k, "scope": scope, "find_seed": find_seed,
               "match_seed": match_seed, "build_seed": build_seed, "foreground_threshold": foreground_threshold}
    options.update({name: str(path.resolve()) if path is not None else None for name, path in paths.items()})
    write_json(output / "run.json", {"sample": sample_data, "command": options, "identity_inputs": original_inputs})


    # ———————————————————————— 开始推理 ————————————————————————
    if command == "infer":
        # see me: Find
        blobs = execute("find", sample_data, [], models, output / "find", find_seed)
        write_json(output / "find.json", {**header, "seed": find_seed, "candidates": blobs})
        progress.message(f"Found {len(blobs)} regions")
        if until == "find":
            return
        # see me: Match
        progress.stage("Match")
        blobs = execute("match", sample_data, blobs, models, output / "find", match_seed)
        for candidate in blobs:
            candidate["predicted_smiles"] = matched_smiles(candidate, smiles)
        write_json(output / "match.json", {**header, "seed": match_seed, "candidates": blobs})
        if until == "match":
            return
    elif command == "plan" or command == "build":
        # plan 和 build 读取已有区域, 如 infer --until match 保存的 match.json. 两者均不重跑 Find 或 Match.
        # plan 写出计划后返回. build 可读取 decisions.json 调整计划, 再提交对接请求.
        blobs = previous["candidates"] if previous is not None else []
        for blob in blobs:
            blob.pop("reference", None)


    # see me: Plan
    if command == "infer":
        if set(numbers) - {row["blob_id"] for row in blobs}:
            raise ValueError("A blob_id is absent from this Find run. Use its XYZ center instead.")
        progress.stage("Build")
    plan_identities = sample_data["identities"]
    # 不加任何额外逻辑; 只有 scope="narrow" 时才会使用 GT 信息过滤(truth 来自 reference.json)
    if truth is not None:
        occurrences = {r["occurrence_id"]: r for r in truth["occurrences"]}              # occurrence_id: 这个 occurrence_id 的信息
        assignments = {r["blob_id"]: r["occurrence_id"] for r in truth["assignments"]}   # blob_id: 这个 blob_id 对应的 GT-occurrence_id
        # 按 truth.identity_types 补足 "type_tag"
        reference_types = truth.get("identity_types", {})
        plan_identities = [
            {**identity, "type_tag": identity.get("type_tag") or reference_types.get(identity["smiles"])}
            for identity in plan_identities
        ]
        for candidate in blobs:
            occurrence = assignments.get(candidate["blob_id"])
            candidate["reference"] = occurrences[occurrence] if occurrence is not None else None

    # 将概率名次、考察次序和实际计划提交号分别写入 plan.json.
    planned = plan_docking(blobs, plan_identities, k=k, scope=scope,
                           foreground_threshold=foreground_threshold, decisions=overrides, seed=build_seed, fixed_seed=seed is not None)
    write_json(output / "plan.json", {**header, "scope": scope, "k": k, "seed": build_seed,
                                     "foreground_threshold": foreground_threshold, "candidates": planned})
    progress.plan(planned)
    if command == "plan":
        return
    # 把中心、手选或预测身份及执行参数传给采样器; 参考坐标和真实归属留在 plan 中.
    originals = defaultdict(list)
    for item in sample_data.get("smiles_inputs", []):
        if item["identity_index"] is not None:
            originals[smiles[item["identity_index"]]].append(item["input_smiles"])

    # D 个实际请求, 每项包含世界坐标 (XYZ, Å)、精确模型身份、采样种子和评分所用原文.
    fields = ("center_xyz_A", "chosen_smiles", "engine", "sampling_seed", "planned_docking_rank")
    requests = []
    for item in planned:
        if item["plan_action"] == "dock":  # 人工指定 dock(自动dock 为 "auto")
            manual = item["manual_input_smiles"]
            texts = [manual] if manual else originals[item["chosen_smiles"]]
            key = "site_id" if "site_id" in item else "blob_id"
            requests.append({key: item[key], **{field: item[field] for field in fields}, "stereo": stereo, "input_smiles": texts})


    # see me: Build
    results = execute("build", sample_data, requests, models, output / "build", build_seed) if requests else []
    write_json(output / "build.json", {**header, "results": results})
    progress.summary(results, output / "build.json")
