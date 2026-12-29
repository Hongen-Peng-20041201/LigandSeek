"""在实验网格上生成受体模拟密度. prepare_density 校验实验图和受体坐标, 再调用 Chimera Classic.

output 下的 exp.npy 和 sim.npy 保存单通道 ZYX 密度. 同名 NPZ 记录世界 XYZ 原点 origin 和体素间距 voxel_size.
"""

import json
import os
from pathlib import Path
import re
import shutil

from ligandseek import DEFAULT_MAP_CONVENTION


def prepare_density(raw: dict, experiment: Path, receptor: Path, base: Path, output: Path) -> dict:
    """使用 AdaLigand 的 Fourier 重采样与 Chimera Classic 的 molmap onGrid.

    - raw: 原始输入参数. resolution 单位 Å, emdb_metadata、rcsb_metadata 指向同一实验的元数据 JSON.
    - raw["map_convention"]: 缺省 mrc 以首采样点减去半个重采样后的体素得到网格下角点. 显式 adaligand 沿用训练时的原点换算.
    - experiment: 实验密度 MRC/map(.gz) 的路径.
    - receptor: 同一世界 XYZ 坐标系中的受体 mmCIF. 用聚合物重原子检查实验图边界, 用 ATOM 重原子生成模拟图.
    - base: raw.json 所在目录, 用于解析元数据相对路径.
    - output: 保存单个样本的两张图及网格几何. 两图通过校验并保存后删除中间目录 chimera_work.
        - exp.npy、sim.npy: float32 (1,Z,Y,X), 单通道实验和模拟密度. Z、Y、X 分别是三个方向的体素数.
        - exp.npz、sim.npz: 两图共用的模型网格几何.
            - origin: float32 (3,), 世界 XYZ 网格下角点, 单位 Å.
            - voxel_size: float32 (3,), 世界 XYZ 三轴实际间距, 单位 Å.
            - canonical_shape_zyx: int32 (3,), 与密度数组后三维逐轴一致.
            - schema_version: uint16 标量, 网格格式版本 2.
            - resolution: sim.npz 专有 float32 标量, 生成模拟图的分辨率, 单位 Å.
            - chimera_version: sim.npz 专有字符串标量, Chimera Classic 实测版本.
    - 返回值: resolution 是生成模拟图采用的 Å 值, resolution_source 指明实际依据, map_convention 是原点解释规则, chimera 是实测版本, atom_count 是模拟使用的 ATOM 重原子数.
    """
    import gemmi
    import mrcfile
    import numpy as np
    from adaligand_preprocessing.artifacts.validation import density_artifact_errors, density_pair_errors, model_map_frame_errors
    from adaligand_preprocessing.external_tools.chimera import ChimeraRunner
    from adaligand_preprocessing.external_tools.model_cif import write_normalized_model_cif
    from adaligand_preprocessing.geometry.mrc import MapGrid, load_map, make_canonical_grid, write_canonical_mrc
    from adaligand_preprocessing.stages.stage_c.pipeline import category_rows, optional_category_rows, selected_atom_rows, split_candidate_atoms
    from adaligand_preprocessing.stages.stage_c.receptor import build_receptor_base_arrays
    from ligandseek.find.inputs import mrc_first_sample

    resolution, source = raw.get("resolution"), "user"
    if resolution is None and (raw.get("emdb_metadata") or raw.get("rcsb_metadata")):
        from adaligand_preprocessing.stages.stage_a import extract_resolution_info

        metadata = {kind: json.loads((base / raw[kind]).read_text(encoding="utf-8")) if raw.get(kind) else {}
                    for kind in ("rcsb_metadata", "emdb_metadata")}
        info = extract_resolution_info(metadata["rcsb_metadata"], metadata["emdb_metadata"])
        resolution, source = info["selected"], info["selected_source"]
    if resolution is None:
        # 只读取明确标为 resolution 且带 Å 单位的 header 标签. 体素间距属于另一物理量.
        with mrcfile.open(experiment, header_only=True) as handle:
            labels = [bytes(s).decode("utf-8", errors="replace").strip() for s in handle.header.label[:int(handle.header.nlabl)]]
        for label in labels:
            match = re.search(r"\bresolution\s*[:=]?\s*(\d+(?:\.\d+)?)\s*(?:angstroms?|Å|A)\b", label, flags=re.I)
            if match and float(match[1]) > 0:
                resolution, source = float(match[1]), "mrc_label"
                break
    if resolution is None:
        resolution, source = 3.0, "default"

    convention = raw.get("map_convention", DEFAULT_MAP_CONVENTION)
    # 原始密度按 ZYX 排列. Fourier 重采样以 1 Å 为目标, 三轴实际间距以输出网格为准.
    native = load_map(experiment, multiply_global_origin=convention == "adaligand")
    grid = make_canonical_grid(native, target_voxel_size=1.0)
    spacing = grid.voxel_size
    origin = grid.origin
    chimera_origin = origin
    if convention == "mrc":
        # (3,), 奇数轴在较小索引处补的原始体素数, 按 XYZ 排列. Fourier 重采样保留补齐后第一个采样点的相位.
        pad_xyz = np.asarray(native.grid.shape[::-1]) % 2
        first = mrc_first_sample(experiment, native.voxel_size) - pad_xyz * native.voxel_size
        origin = np.asarray(first - 0.5 * spacing, dtype=np.float32)
        # 标准 MRC 向 Chimera 传首采样点; 历史 adaligand 条件沿用生产适配器写出的原点.
        chimera_origin = np.asarray(first, dtype=np.float32)
    del native
    # AdaLigand 的单图检查接收 (1,Z,Y,X) 密度和两组 (3,) 世界 XYZ 几何. 允许实际间距略偏离 1 Å.
    exp = {"grid": grid.grid[None], "origin": origin, "voxel_size": spacing}
    exp_errors = density_artifact_errors(exp, require_unit_voxel=False)
    if exp_errors:
        raise ValueError(f"{experiment}: {exp_errors}")

    # 同 Find 一样, 只取第一个模型中每个重原子的首选位置. _entity 将分子编号映射到类型, 如 "1" 对应 "polymer".
    block = gemmi.cif.read(str(receptor)).sole_block()
    atom_rows = selected_atom_rows(category_rows(block, "_atom_site."))
    entity_types = {str(row["id"]): str(row["type"]).lower() for row in optional_category_rows(block, "_entity.")}
    if entity_types:
        _, receptor_atoms = split_candidate_atoms(atom_rows, entity_types)
    else:
        # CryoAtom2 的最终 CIF 可能没有 _entity, 此时沿用原适配器的 ATOM 受体定义.
        receptor_atoms = [atom for atom in atom_rows if str(atom["group_PDB"]).upper() == "ATOM"]
    # float32 (N,3), N 个受体重原子的世界 XYZ 坐标, 单位 Å. 在启动 Chimera 前核对两个包围盒是否相交.
    receptor_coords = build_receptor_base_arrays(receptor_atoms)["coords"]
    frame_errors = model_map_frame_errors(exp, receptor_coords)
    if frame_errors:
        raise ValueError(f"{receptor} / {experiment}: {frame_errors}")

    geometry = {"origin": origin, "voxel_size": spacing, "canonical_shape_zyx": np.asarray(grid.grid.shape, dtype=np.int32),
                "schema_version": np.uint16(2)}
    np.save(output / "exp.npy", grid.grid[None], allow_pickle=False)
    np.savez(output / "exp.npz", **geometry)

    runner = ChimeraRunner([os.environ.get("LIGANDSEEK_CHIMERA", "chimera")])
    work = output / "chimera_work"
    work.mkdir()
    stats = write_normalized_model_cif(receptor, work / "receptor.cif", atom_only=True)
    write_canonical_mrc(work / "grid.mrc", MapGrid(grid.grid, spacing, chimera_origin))
    version = runner.probe(work)
    runner.molmap_on_grid(work / "receptor.cif", work / "grid.mrc", work / "density.mrc", resolution=float(resolution), scratch_dir=work)
    simulated = load_map(work / "density.mrc", multiply_global_origin=False)
    # 模拟密度 [Z,Y,X] -> [1,Z,Y,X]. adaligand 直接核对原点. mrc 先核对首采样点, 再和实验图共用下角点.
    sim = {"grid": simulated.grid[None], "origin": simulated.origin, "voxel_size": simulated.voxel_size}
    if convention == "mrc":
        np.testing.assert_allclose(simulated.origin, chimera_origin, rtol=0, atol=1e-5)
        sim["origin"] = origin
    errors = density_pair_errors(exp, sim, receptor_coords)
    if errors:
        raise ValueError(f"{experiment} / {work / 'density.mrc'}: {errors}")
    np.save(output / "sim.npy", simulated.grid[None], allow_pickle=False)
    np.savez(output / "sim.npz", **geometry, resolution=np.float32(resolution), chimera_version=np.asarray(version))
    shutil.rmtree(work)
    return {"resolution": float(resolution), "resolution_source": source, "map_convention": convention, "chimera": version, "atom_count": stats["n_atoms"]}
