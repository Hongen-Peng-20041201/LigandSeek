"""为一个原始样本建立可迁移的 Infer 输入. prepare_sample 写 output/sample.json 及相对路径指向的受体、密度和语言向量, prepare.json 记录原文与来源."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import mkdtemp

from ligandseek import DEFAULT_MAP_CONVENTION, progress


def prepare_sample(raw: Path, models: Path, output: Path) -> Path:
    """从 raw 指定的单样本 JSON 得到 output/sample.json. 一次准备全部成功后发布目录.

    - raw: UTF-8 JSON 路径. experimental_map 指原始实验图, smiles 是用户输入的字符串列表. receptor_cif 或按种类给出的 FASTA 决定受体来源.
    - models: 本次安装的模型资产根目录. libraries/AdaLigand 中保存所调用的密度与语言模型生产函数.
    - output: 尚不存在的新目录. 允许多个不同输出目录共享同一组只读输入.
    - sample.json: 单个样本的 JSON 字典. 所有路径相对于该文件.
        - sample_id: 小写样本标识, 如 "9bjj".
        - receptor_source: 受体来源, "ca2" 或 "deposited".
        - receptor_cif: 受体文件 receptor.cif, 世界 XYZ 坐标, 单位 Å.
        - map_convention: 实验图原点约定, 缺省为 "mrc", 也可显式指定 "adaligand".
        - experimental_map: 实验密度 exp.npy, float32 (1,Z,Y,X), 单通道, 后三轴分别是 Z、Y、X 方向的体素数.
        - simulated_map: 模拟密度 sim.npy, 与实验密度形状及网格相同. 两图同名 NPZ 的几何字段见 prepare_density.
        - identities: I 个不同的非空模型字符串按升序排列.
            - smiles: 该身份交给 SMI-TED 的精确字符串, 如 "CCO".
            - embedding: 包含 float32 (768,) 向量的 NPZ 相对路径, 无可用向量时为 None.
        - smiles_inputs: 与用户输入顺序一致的 S 项列表, 同一身份允许对应多项原文.
            - input_smiles: 未经化学转换的原文, 如 "OCC".
            - identity_index: identities 的零基下标, 空白输入对应 None.
    - prepare.json: 来源记录, JSON 字典. 计算完成一个阶段后更新相应字段.
        - input: 原始样本 JSON 的绝对路径.
        - experimental_map: 原始实验图的绝对路径.
        - models: 本次模型资产根目录.
        - smi_ted_model: SMI-TED 模型目录.
        - smiles_inputs: 同 sample.json 的逐输入映射.
        - receptor: 受体来源、序列和生成命令, 字段见 prepare_receptor.
        - density: 分辨率、原点约定、Chimera 版本及原子数, 字段见 prepare_density.
    - cryoatom2.log: 只在运行 CryoAtom2 时写入命令、版本、程序输出及退出状态.
    - smi_ted.log: SMI-TED 编码命令、程序输出及退出状态. 每个身份的编码状态文件见 encode_records.
    - 返回值: 已发布的 sample.json 绝对路径, 可传给公开 Infer 入口.
    """
    raw, models, output = Path(raw).resolve(), Path(models).resolve(), Path(output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    ada = models / "libraries/AdaLigand/Data_Preprocessing/Ori_Data"
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (str(ada), env.get("PYTHONPATH"))))
    python = env.get("LIGANDSEEK_PREPARE_PYTHON", sys.executable)
    # 失败时保留本次未完成目录及外部程序的真实输出. 并发调用拥有不同的工作目录, 只有完整样本会发布到 output.
    staging = Path(mkdtemp(dir=output.parent, prefix=f"{output.name}.unfinished-"))
    print(f"Prepare 工作目录 {staging}", flush=True)
    with progress.delegate(env):
        subprocess.run([python, "-B", __file__, str(raw), str(models), str(staging)], env=env, check=True)
    staging.rename(output)
    return output / "sample.json"


# ================================================================================================
def assemble_sample(raw_path: Path, models: Path, output: Path) -> None:
    """化学解释器的阶段入口. raw_path、models、output 均为绝对路径, output 是单次准备独占的目录.

    - raw_path: 用户样本 JSON. smiles 的下标对应用户输入顺序, 身份下标对应精确 prepared_smiles 的排序.
    - models: 已安装的模型资产根. 受体密度和 SMI-TED 使用各自的原生产入口.
    - output: 写 receptor.cif、exp/sim.npy 和几何 NPZ、smi_ted_289m 向量集、prepare.json 和 sample.json. 字段见 prepare_sample, 示例见 INPUTS.md.
    """
    from ligandseek_prepare.chemistry import prepare_smiles
    from ligandseek_prepare.density import prepare_density
    from ligandseek_prepare.language import encode_records
    from ligandseek_prepare.receptor import prepare_receptor
    from ligandseek.pipeline import read_json, write_json

    raw = read_json(raw_path)
    if raw.get("map_convention", DEFAULT_MAP_CONVENTION) not in ("adaligand", "mrc"):
        raise ValueError("map_convention must be adaligand or mrc")
    experiment = (raw_path.parent / raw["experimental_map"]).resolve()
    sample_id = str(raw.get("sample_id", experiment.name.split(".")[0])).lower()
    if not re.fullmatch(r"[a-z0-9][a-z0-9._-]*", sample_id):
        sys.exit("sample_id 需要以字母或数字开头, 并仅使用字母、数字、句点、下划线或短横线.")

    # S 个输入保留原文与顺序. 完全相同的原文只转换一次, 模型字符串不能重复送回化学准备.
    original_smiles = [raw["smiles"]] if isinstance(raw["smiles"], str) else raw["smiles"]
    prepared = {text: prepare_smiles(text) for text in dict.fromkeys(original_smiles)}
    # I 个不同的非空模型字符串. SMI-TED 的 candidate_id 和 Match、Build 读取的 identities 下标完全一致.
    axis = sorted({smiles for smiles in prepared.values() if smiles is not None})
    identity_index = {smiles: index for index, smiles in enumerate(axis)}
    records = [{"candidate_id": index, "object_key": smiles, "smiles": smiles, "type_tag": None}
               for index, smiles in enumerate(axis)]
    # 长度 S. 如 OCC 和 CCO 共享同一个身份下标, 但保留各自输入原文.
    aliases = [{"input_smiles": text, "identity_index": identity_index.get(prepared[text])} for text in original_smiles]

    sources = {"input": str(raw_path), "experimental_map": str(experiment), "models": str(models), "smiles_inputs": aliases,
               "smi_ted_model": os.environ.get("LIGANDSEEK_SMITED_MODEL", str(models / "smi_ted_289m"))}
    # 每个耗时步骤返回时即可在未完成目录查到它实际采用的参数. sample.json 最后写入.
    provenance = output / "prepare.json"
    write_json(provenance, sources)
    if raw.get("receptor_cif"):
        progress.step("Using supplied receptor")
    else:
        progress.step("CryoAtom2: building receptor", output / "cryoatom2.log")
    sources["receptor"] = receptor = prepare_receptor(raw, experiment, raw_path.parent, output)
    write_json(provenance, sources)
    progress.step("Preparing density maps")
    sources["density"] = density = prepare_density(raw, experiment, output / "receptor.cif", raw_path.parent, output)
    write_json(provenance, sources)
    progress.step(f"SMI-TED: encoding {len(records)} identities", output / "smi_ted.log")
    language = encode_records(sample_id, records, models, output) / sample_id
    progress.step("Saving sample")
    statuses = [json.loads(line) for line in (language / "results.jsonl").read_text(encoding="utf-8").splitlines()]
    identities = []
    for status in statuses:
        # 保持向量与规范候选一一对齐. 官方编码失败或出现非有限分量时, 此槽保留名字, Match 返回空分数.
        embedding = None
        if status["status"] == "encoded" and status["diagnostics"]["all_finite"]:
            embedding = (language / status["output_file"]).relative_to(output).as_posix()
        identities.append({"smiles": status["prepared_smiles"], "embedding": embedding})
    sample = {"sample_id": sample_id, "experimental_map": "exp.npy", "simulated_map": "sim.npy", "receptor_cif": "receptor.cif",
              "receptor_source": receptor["source"], "map_convention": density["map_convention"],
              "identities": identities, "smiles_inputs": aliases}
    write_json(output / "sample.json", sample)


if __name__ == "__main__":
    with progress.worker():
        assemble_sample(*map(Path, sys.argv[1:]))
