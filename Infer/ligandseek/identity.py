"""在 Infer 启动模型前统一候选配体顺序并对齐所有索引、旧得分与人工配体选择.

主要入口为 arrange_identities. 本模块不直接写盘, 只原地整理传入的样本字典、旧候选结果和人工决定列表, 并返回排序前的配体列表供 pipeline.py 写入 run.json.
"""

import json
import os
import subprocess
import sys


def arrange_identities(sample: dict, decisions: list[dict], previous: dict | None) -> list[dict]:
    """统一单个样本的候选配体顺序, 并同步更新原文下标、旧 Match 得分和人工指定配体.

    维度符号:
        - I: 候选配体经过去立体标记(手性)、规范化(但保留 H)后, 手性身份数. Prepare 已按准备好的 SMILES 精确字符串去重并按字典序升序排列, Find、Match、Plan、Build 四个阶段共用此顺序.

    输入参数:
        - sample: dict, 从 sample.json 读入的单个样本配置; 本函数会原地修改其中的 identities 和 smiles_inputs.
            - sample["identities"]: list[dict], Prepare 输出的长度为 I; 每项是一条 Prepare 阶段准备好的候选配体记录, 如 {"smiles": "CCO", "embedding": ".../candidate_0.npz", "type_tag": "small_molecule", "ccd_id": "EOH"}, 其中 smiles 为必填的标准化 SMILES 字符串, embedding、type_tag、ccd_id 为可选字段.
            - sample["smiles_inputs"]: 可选 list[dict]; 按用户最初输入顺序记录原始 SMILES 及指向 sample["identities"] 的下标, 如 [{"input_smiles": "OCC", "identity_index": 0}, {"input_smiles": " ", "identity_index": None}], identity_index 为 None 表示空白输入或预处理失败.
        - decisions: list[dict], 从 decisions.json 读入的人工对接或跳过决定列表; 本函数会原地修改其中带非空 smiles 的条目.
            - decisions[*]["smiles"]: 可选 str; 用户手写的配体 SMILES 原文, 如 "OCC" 或样本中原本没有的新配体 "c1ccccc1", 为 None 或缺省时跳过标准化.
        - previous: dict 或 None, 同一样本此前生成的 find.json 或 match.json 内容; 从头运行 infer 时为 None, 非空时原地重排得分列.
            - previous["identity_smiles"]: list[str], 上一次预测记录的标准 SMILES 顺序, 如 ["CCO", "CCN"], 用于解释每个候选区域 identity_scores 各列对应的配体.
            - previous["candidates"]: list[dict], 候选密度区域列表; 每个区域中的 identity_scores 为与 previous["identity_smiles"] 逐列对齐的浮点得分列表或 None, Find 阶段全为 None, 单个配体未编码时该列为 None.

    原地修改与副作用:
        - sample["identities"]: 按 smiles 字符串升序长度 I 的列表;
        - sample["smiles_inputs"]: 保持原有列表顺序和 input_smiles 文本不变, 将每个非空 identity_index 从排序前下标, 更新为新 sample["identities"] 中的零基下标.
        - previous: 集合一致时按 SMILES 重排每个区域的 identity_scores 列顺序, 并将 previous["identity_smiles"] 更新为新顺序.
        - decisions: 对每条 smiles 非 None 的人工决定, 写入 input_smiles 保留手写原文并将 smiles 改为标准 SMILES; 仅当原文不在已有映射表中时, 通过环境变量 LIGANDSEEK_PREPARE_PYTHON (缺省为当前 sys.executable) 启动一次子进程 ligandseek_prepare.chemistry 批量完成化学标准化.
        - 边界说明: 本函数不写磁盘, 不对已在 sample["identities"] 中的标准 SMILES 再次做化学转换, 也不合并不同精确 SMILES 的得分列.

    返回值仅用作兼容:
        - identity_inputs: list[dict], 长度与读入的 sample["identities"] 相同, 正常为 I, 按原顺序逐项记录, 供 pipeline.py 写入 run.json 的 identity_inputs 字段留档.
            - identity_inputs[*]["input_smiles"]: str, 排序前 sample["identities"] 对应位置的标准 SMILES, 如 "CCO"; 注意这里不是用户手写原文, 查用户原文需读取 sample["smiles_inputs"].
            - identity_inputs[*]["smiles"]: str, 与同项 input_smiles 完全相同的标准 SMILES, 如 "CCO".

    例子:
        - 假设输入 sample["identities"] 依次为 ["CCO", "CCN"] (I=2), sample["smiles_inputs"] 为 [{"input_smiles": "OCC", "identity_index": 0}, {"input_smiles": " ", "identity_index": None}], previous["identity_smiles"] 为 ["CCO", "CCN"] 且某区域 identity_scores 为 [0.8, 0.2], decisions 含 [{"blob_id": 1, "smiles": "OCC"}, {"center_xyz_A": [1, 2, 3], "smiles": "c1ccccc1"}].
        - 执行后 sample["identities"] 按字典序重排为 ["CCN", "CCO"] (I=2); sample["smiles_inputs"][0]["identity_index"] 从 0 更新为 1, 第二项保持 None.
        - previous["identity_smiles"] 更新为 ["CCN", "CCO"], 该区域 identity_scores 重排为 [0.2, 0.8].
        - decisions 第一项命中已有映射, 变为 input_smiles="OCC"、smiles="CCO"; 第二项 "c1ccccc1" 未在样本中出现, 仅将它送入 ligandseek_prepare.chemistry 子进程完成标准化.
    """
    original = sample["identities"]
    # list[str], 长度为 I, 备份.
    source = [item["smiles"] for item in original]
    by_smiles = {}
    for item in original:
        entry = by_smiles.setdefault(item["smiles"], item)
        for field in ("embedding", "type_tag", "ccd_id"):
            if not entry.get(field) and item.get(field):
                entry[field] = item[field]
    # list[str], 长度 I, Prepare 已去重, 这里只将 by_smiles 的键按字典序升序排列并返回一个新列表.
    axis = sorted(by_smiles)
    sample["identities"] = [by_smiles[key] for key in axis]
    # dict[str, int], 标准 SMILES 到新 sample["identities"] 下标的映射.
    position = {key: index for index, key in enumerate(axis)}

    # dict[str, str], 将会是输入原 SMILES(原本长度为 S) 到目标标准 SMILES(长度为 I)的对照表; 已准备好的身份即使含显式氢也不再做化学转换.
    prepared = {key: key for key in axis}
    for raw in sample.get("smiles_inputs", []):  # 长度为用户原始输入数
        index = raw["identity_index"]
        if index is not None:
            key = source[index]
            raw["identity_index"] = position[key]  # 更新 position
            prepared[raw["input_smiles"]] = key

    if previous is not None:
        if any(row["identity_scores"] is not None for row in previous["candidates"]) and set(previous["identity_smiles"]) != set(axis):
            raise ValueError("Match scores require the same prepared SMILES. Rerun Match after changing identities.")
        # 按标准 SMILES 的顺序(axis)重排 previous 的得分纪录
        for blob in previous["candidates"]:
            if blob["identity_scores"] is not None:
                scores = dict(zip(previous["identity_smiles"], blob["identity_scores"], strict=True))
                blob["identity_scores"] = [scores.get(key) for key in axis]
        previous["identity_smiles"] = axis

    # 只把尚未出现在 prepared 中的人工手写 SMILES 批量交给化学环境做标准化.
    manual = [item for item in decisions if item.get("smiles") is not None]
    new = sorted({item["smiles"] for item in manual} - prepared.keys())
    if new:
        python = os.environ.get("LIGANDSEEK_PREPARE_PYTHON", sys.executable)
        result = subprocess.run([python, "-B", "-m", "ligandseek_prepare.chemistry"],
                                input=json.dumps(new), text=True, stdout=subprocess.PIPE, check=True)
        prepared.update(zip(new, json.loads(result.stdout), strict=True))
    for item in manual:
        text = item["smiles"]
        item.update(input_smiles=text, smiles=prepared[text])
    return [{"input_smiles": key, "smiles": key} for key in source]
