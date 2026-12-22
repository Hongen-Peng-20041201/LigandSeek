"""在预测位点调用 DG-PocketXMol Centre 并按模型原规则对姿态排名.

build 按所选请求顺序发布 directory/<blob_id>/ 或 directory/site_<site_id>/. result.json、candidates.json、poses.sdf 和 confidence.npz 沿用原采样器格式. ranking.json 保存逐姿态评分和模型首选编号.
"""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .. import progress


def stereo_template(graph, request: dict):
    """给原评分器选择一个不带坐标的立体模板, 返回 RDKit Mol 和采用原因.

    - graph: 根据本次 chosen_smiles 读取的 RDKit 分子. 只复制它, 不改变采样图.
    - request.input_smiles: 同一模型身份对应的用户原文列表. 手工指定身份时只用该条原文, 如 "C[C@H](F)Cl".
    - request.stereo: False 时不检查用户声明的立体构型. 原评分器对无立体标记的模板直接判为通过, 因此可正常评分的姿态都保留同一分值 1.

    返回无构象的 RDKit 分子和来源标记 stereo_source. 只有 explicit 的模板带立体约束.
        - explicit: 有且仅有一种显式立体模板, 且重原子图匹配. 同一模板重复出现只计一次.
        - disabled: 显式关闭约束.
        - unspecified: 缺少可解析且声明立体构型的原文.
        - ambiguous: 同一身份对应多个不同的显式模板, 如两种对映体.
        - template_mismatch: 任一已声明的模板与采样分子图不匹配.
    """
    from rdkit import Chem

    # 始终复制, 不改训练图和原子排列. 旧样本的精确字符串也可能保留立体标记.
    neutral = Chem.Mol(graph)
    neutral.RemoveAllConformers()
    Chem.RemoveStereochemistry(neutral)
    if not request["stereo"]:
        return neutral, "disabled"

    templates = {}
    for text in request["input_smiles"]:
        mol = Chem.MolFromSmiles(text)
        if mol is None:
            continue
        # 读取原文明确声明的原子或键的立体标记. 不从沉积坐标推断用户意图.
        atom_stereo = any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms())
        bond_stereo = any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in mol.GetBonds())
        if atom_stereo or bond_stereo:
            # 先忽略手性核对模板和采样图. 原子次序可以不同, 评分时再按预测坐标做带手性的全图匹配.
            if (mol.GetNumAtoms() != neutral.GetNumAtoms() or mol.GetNumBonds() != neutral.GetNumBonds()
                    or not neutral.HasSubstructMatch(mol)):
                return neutral, "template_mismatch"
            # 只比较原文之间的立体声明. 这个键不写回 prepared_smiles.
            templates[Chem.MolToSmiles(mol, isomericSmiles=True)] = mol
    if len(templates) == 1:
        return next(iter(templates.values())), "explicit"
    return neutral, "ambiguous" if templates else "unspecified"


# ================================================================================================
def build(sample: dict, requests: list[dict], models: Path, directory: Path) -> list[dict]:
    """给每个选定区域的精确 SMILES 生成世界坐标构象. 一次提交包含 50 个姿态, 每个姿态采样 100 步.

    - sample: sample_id 对应本次受体与实验图. 已有候选独立进入 Build 时, 用 experimental_map、receptor_cif、simulated_map 生成同网格输入.
    - requests: 按计划号排列的区域列表. blob_id 标识样本内区域, site_id 标识独立位点, 二者只取其一. center_xyz_A 是给定的世界 XYZ 中心 (3,), 单位 Å, chosen_smiles 是自动或人工指定的身份, sampling_seed 是该请求独立的整数种子.
    - requests[*].input_smiles: 原文列表, 仅用于评分. stereo 为 False 时关闭用户立体约束.
    - models/build/train.yml、step=24800.ckpt: 原 Centre 配置及训练参数. 采样使用训练模型的 RA 全原子受体、中心口袋、32 近邻与局部密度条件.

    每个请求写入 directory/<blob_id>/ 或 directory/site_<site_id>/:
        - result.json: 采样器原记录, 包含种子、成功数、采样步数、峰值显存及输出文件名.
        - scientific_input.json: 记录 given_center_xyz_A 世界坐标、prepared_smiles 精确模型字符串和 sampling_seed 实际种子.
        - candidates.json: 按原 sample_index 保留每次采样尝试, 包括失败.
        - poses.sdf: 成功生成的重原子世界 XYZ, 单位 Å, 由零基 sdf_index 索引.
        - confidence.npz: sample_index 连接原采样编号, confidence_pos_traj 形状 (成功姿态数, 重原子数, 步数).
        - ranking.json: 逐姿态评分、原始输入和首选姿态编号.
            - pdb_id: 本次样本的小写编号, 如 "9bjj".
            - source_blob_index: 请求对应的原始 blob_id. 独立位点改用 site_id.
            - stage: 采样协议 "local-c1".
            - stereo_source: 见 stereo_template. 没有姿态文件时为 "no_pose".
            - input_smiles: 本次选择模板时提供的原文列表.
            - candidate_metrics: 按 sample_index 保存评分. self_ranking 为轨迹置信度 cfd_traj 加 no_clashes、stereo 两个布尔值, 不使用参考 RMSD.
            - top1_sample_index: 按 self_ranking 降序及 sample_index 升序得到的首选采样编号, 无可评分姿态时为 None.

    返回按提交次序排列的字典列表. blob_id 是原区域编号, 独立位点用 site_id 代替, docking_rank 从 1 起, status 为 success、partial 或 failed. pose_file 是相对 directory 的路径或 None, top1_sample_index 同排名文件, failure_reason 保存第一个失败原因或 None.
    """
    from easydict import EasyDict
    from rdkit import Chem

    from docking.assets import read_receptor
    from docking.dataset import ConditionedDockingDataset
    from docking.evaluation import build_receptor_molecule, rank_candidate_metrics, score_saved_candidates
    from docking.sampling import build_sampling_noiser, load_sampling_runtime, sample_occurrence
    from docking.smiles import read_smiles_graph
    from ligandseek.match.chemistry import prepare_graphs

    if not requests:
        return []
    sample_id = sample["sample_id"].lower()
    inputs = directory.parent / "find" / "inputs"
    if not inputs.is_dir():
        from ligandseek.find.inputs import prepare_inputs

        inputs = directory / "inputs"
        prepare_inputs(sample, inputs, models / "ccd")

    # 自动链复用 Match 本次生成的 graph.npz 与 symmetries.npz. 独立 Build 或手工指定集合外身份时, 为所有实际请求重新构图.
    directory.mkdir(parents=True, exist_ok=True)
    chemistry = directory.parent / "match" / "chemistry"
    supplied = {identity["smiles"] for identity in sample["identities"]}
    if not chemistry.is_dir() or any(r["chosen_smiles"] not in supplied for r in requests):
        chemistry = directory / "chemistry"
        prepare_graphs([r["chosen_smiles"] for r in requests], chemistry)

    config = EasyDict(
        model_name="local_cov-C", train_config=str(models / "build" / "train.yml"),
        checkpoint=str(models / "build" / "step=24800.ckpt"), receptor_branch="RA",
        device="cuda", num_candidates=50, batch_size=50, num_steps=100, split="inference",
        dataset=EasyDict(root=str(inputs), smiles_root=str(chemistry), knn=32, pocket_mode="center"),
    )
    progress.step("Loading docking model")
    training, model_config, model, featurizer, transforms, sampling = load_sampling_runtime(config)
    noiser = build_sampling_noiser(config, training, sampling, featurizer)
    records = [{
        "pdb_id": sample_id, "candidate_id": request.get("site_id", request.get("blob_id")), "prepared_smiles": request["chosen_smiles"],
        "given_center_xyz_A": request["center_xyz_A"], "sampling_seed": request["sampling_seed"],
        "views": [], "center_offset_xyz_A": [0.0, 0.0, 0.0],
    } for request in requests]
    dataset = ConditionedDockingDataset(config.dataset, records, transforms, "RA", density_config=model_config.density)
    # 评碰撞用当前所选受体的完整标准重原子, 即使某原子不在用于生成的局部口袋内也保留.
    receptor = build_receptor_molecule(read_receptor(inputs / "parse" / sample_id / "receptor_tokens.npz"))
    results = []
    # 原采样器的输出按 split/protocol/PDB/blob 嵌套. 在同一文件系统内完成写盘与自评分, 再一次移动完整的 blob 目录.
    with TemporaryDirectory(prefix=".sampling-", dir=directory) as staging:
        config.output_root = staging
        # 用户要求所有样本共用同一对接流程. 单次实验的续跑记录在正式流程之外保存.
        progress.count("Requests", 0, len(requests), f"Docking {progress.request_name(requests[0])}")
        for index, (request, record) in enumerate(zip(requests, records)):
            result = sample_occurrence(dataset, index, model, noiser, featurizer, config, "local-c1")
            # 原采样器要求整数 candidate_id. 每次提交结束立即移走目录, 同号 Site 与 Blob 互不覆盖.
            number = record["candidate_id"]
            site = "site_id" in request
            native = Path(staging) / config.split / "local-c1" / sample_id / str(number)
            (native / "scientific_input.json").write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8")
            candidates = json.loads((native / result["candidate_file"]).read_text(encoding="utf-8"))
            template, poses, stereo_source = None, [], "no_pose"
            if result["pose_file"]:
                # 无构象的模板仅确定本次预测身份声明的立体标记, 坐标由原输出 SDF 提供.
                graph = read_smiles_graph(str(chemistry), record["prepared_smiles"])["mol"]
                template, stereo_source = stereo_template(graph, request)
                poses = list(Chem.SDMolSupplier(str(native / result["pose_file"]), sanitize=True, removeHs=True))
            metrics = score_saved_candidates(candidates, poses, receptor, template, rmsd_reference=None)
            ranked = rank_candidate_metrics(metrics)
            top = ranked[0]["sample_index"] if ranked else None
            ranking = {"pdb_id": sample_id, ("site_id" if site else "source_blob_index"): number, "stage": "local-c1",
                       "stereo_source": stereo_source, "input_smiles": request["input_smiles"],
                       "candidate_metrics": metrics, "top1_sample_index": top}
            (native / "ranking.json").write_text(json.dumps(ranking, ensure_ascii=False, allow_nan=False, indent=2), encoding="utf-8")
            target = directory / (f"site_{number}" if site else str(number))
            native.rename(target)
            pose_file = (Path(target.name) / result["pose_file"]).as_posix() if result["pose_file"] else None
            results.append({
                ("site_id" if site else "blob_id"): number, "docking_rank": index + 1, "status": result["status"],
                "pose_file": pose_file, "top1_sample_index": top,
                "failure_reason": next((c["error"] for c in candidates if c["error"]), None),
            })
            progress.docked(results, requests)
    return results
