"""从沉积结构独立提取可视化实例, 检查结构与 Find 共用资料."""

from pathlib import Path
from shutil import copyfile
from subprocess import CalledProcessError
from tempfile import TemporaryDirectory
from zipfile import BadZipFile

import gemmi
import numpy as np
from rdkit import Chem

from adaligand_preprocessing.stages.stage_c.ligand_objects import Atom, _extract_atom_features, get_ccd_mol
from adaligand_preprocessing.stages.stage_c.pipeline import (
    UnionFind, add_branch_edges, add_ccd_internal_edges, add_struct_conn_edges, build_all_atom_lookup,
    build_components, build_het_indices, category_rows, optional_category_rows, selected_atom_rows, split_candidate_atoms,
)
from docking.assets import BOND_TYPES, CHIRAL_TYPES, LIGAND_ELEMENTS, read_receptor
from ligandseek.ccd import materialize_components


def _rebuild_inputs(assets: dict, models: Path, work: Path) -> Path:
    """只在临时目录复用 Find 的受体解析和密度准备, 不启动推理或补写共享 CCD 缓存."""
    from ligandseek.find.inputs import prepare_inputs

    simulation = assets["simulated_map"]
    simulation.resolve(strict=True).relative_to(work.parent)
    if simulation.suffix.lower() == ".npy":
        simulation.with_suffix(".npz").resolve(strict=True).relative_to(work.parent)

    cache = work / "receptor-ccd"
    cache.mkdir()
    source = models / "ccd"
    block = gemmi.cif.read(str(assets["receptor_cif"])).sole_block()
    for code in set(block.find_values("_atom_site.label_comp_id")):
        if not code.isascii() or not code.isalnum():
            raise ValueError("Invalid receptor CCD identifier")
        template = source / f"{code.upper()}.pkl"
        if template.is_file():
            copyfile(template, cache / template.name)
    dictionary = source / "components.cif.gz"
    if dictionary.is_file():
        (cache / dictionary.name).symlink_to(dictionary.resolve())
    inputs = work / "inputs"
    prepare_inputs(assets, inputs, cache)
    return inputs


def analyze(cif: Path, inputs: Path, assets: dict, models: Path, work: Path) -> list[dict]:
    """按 Stage C 的顺序提取参考配体, 逐实例标注可视化资格. 不读取预测身份、位置或排名.

    - cif: 含受体和配体的单数据块 mmCIF.
    - inputs: 本次 find/inputs, 包含 parse 和 density.
    - assets: 含样本编号、输入受体及两张密度图的样本记录. 缺少缓存时在 work 中解析.
    - models: 安装的模型目录, 只读其 ccd 子目录中的模板和固定版词典.
    - work: 已创建的临时目录, 仅在此处补齐本次需要的 CCD 模板.

    每条记录对应一个实例. id 从 0 起, name 为 CCD 编号或其组合, type_tag 为 Stage C 分类.
    residues 按作者链号 chain、残基号 number、插入码 insertion 和残基名 name 定位.
    eligible 为 True 或 False, 判定材料缺失时为 None. reason 记录排除或无法判定的原因.
    """
    block = gemmi.cif.read(str(cif)).sole_block()
    atoms = selected_atom_rows(category_rows(block, "_atom_site."))
    entities = {row["id"]: row["type"].lower() for row in category_rows(block, "_entity.")}
    chem_types = {row["id"].upper(): row["type"].upper() for row in optional_category_rows(block, "_chem_comp.")
                  if "id" in row and "type" in row}
    # Stage C 已选择首个模型和备选构象, 并在这里排除水、添加剂和受体聚合物.
    het, _ = split_candidate_atoms(atoms, entities)
    if not het:
        return []
    residue_atoms, atom_lookup = build_het_indices(het)
    union = UnionFind(len(het))
    covalent, inter_bonds = set(), set()
    templates, unavailable = {}, {}
    with TemporaryDirectory(dir=work, prefix="ccd-") as temporary:
        cache = Path(temporary)
        source = models / "ccd"
        # 组分名来自外部 mmCIF. 只把标准 CCD 编号用于本地文件查找.
        codes = {atom["label_comp_id"] for atom in het}
        for code in codes:
            if not code.isascii() or not code.isalnum():
                unavailable[code] = "invalid_ccd_id"
            elif (source / f"{code}.pkl").is_file():
                copyfile(source / f"{code}.pkl", cache / f"{code}.pkl")
        missing = {code for code in codes - unavailable.keys() if not (cache / f"{code}.pkl").is_file()}
        dictionary = source / "components.cif.gz"
        if missing and dictionary.is_file():
            (cache / dictionary.name).symlink_to(dictionary.resolve())
            try:
                materialize_components(missing, cache)
            except (OSError, RuntimeError, ValueError, KeyError) as error:
                for code in missing:
                    if not (cache / f"{code}.pkl").is_file():
                        unavailable[code] = f"ccd_dictionary: {error}"

        report = {"warnings": []}
        indexed = {key: indices for key, indices in residue_atoms.items() if key[1] not in unavailable}
        add_ccd_internal_edges(union, indexed, cache, report, allow_ccd_fetch=False)
        for warning in report["warnings"]:
            unavailable[warning["ccd_id"]] = warning["error"]
        # 缺少组分模板时不能按键连接. 仍把该沉积残基作为一个可见对象, 避免每个原子各生成一个模型.
        for key, indices in residue_atoms.items():
            if key[1] in unavailable:
                first = next(iter(indices.values()))
                for index in indices.values():
                    union.union(first, index)
        for code in codes - unavailable.keys():
            templates[code] = get_ccd_mol(code, cache, allow_fetch=False)

    add_branch_edges(union, optional_category_rows(block, "_pdbx_branch_scheme."),
                     optional_category_rows(block, "_pdbx_entity_branch_link."), residue_atoms, inter_bonds)
    add_struct_conn_edges(union, optional_category_rows(block, "_struct_conn."), atom_lookup,
                          build_all_atom_lookup(atoms), het, covalent, inter_bonds, entities)
    occurrences = build_components(block.name.lower(), union, het, residue_atoms, covalent, inter_bonds, entities, chem_types)
    occurrences.sort(key=lambda entry: entry["sort_key"])

    # 所有小分子共用同一组受体和图. 可读取但不符合要求的资料判为不通过, 无法读取则保留未知.
    common, common_reason = True, None
    sample = assets["sample_id"].lower()
    if any(entry["type_tag"] == "small_molecule" for entry in occurrences):
        try:
            if not inputs.is_dir():
                inputs = _rebuild_inputs(assets, models, work)
            density = inputs / "density" / sample
            coords = read_receptor(inputs / "parse" / sample / "receptor_tokens.npz")["coords"]
            if not len(coords) or not np.isfinite(coords).all():
                common_reason = "empty_or_nonfinite_standard_receptor"
            geometry = []
            for name in ("exp", "sim"):
                if common_reason:
                    break
                matrix = np.load(density / f"{name}.npy", mmap_mode="r", allow_pickle=False)
                if matrix.ndim != 4 or matrix.shape[0] != 1 or min(matrix.shape[1:]) < 48:
                    common_reason = f"{name}_map_shape:{matrix.shape}"
                    break
                # (1, Z, Y, X) 的图沿 Z 轴每次检查至多 32 层, 避免复制整张图.
                if any(not np.isfinite(matrix[0, z:z + 32]).all() for z in range(0, matrix.shape[1], 32)):
                    common_reason = f"{name}_map_nonfinite"
                    break
                with np.load(density / f"{name}.npz", allow_pickle=False) as grid:
                    origin, spacing = grid["origin"], grid["voxel_size"]
                if (origin.shape != (3,) or spacing.shape != (3,) or not np.isfinite(origin).all()
                        or not np.isfinite(spacing).all() or np.any(spacing <= 0)):
                    common_reason = f"{name}_map_geometry"
                    break
                geometry.append((matrix.shape[1:], origin, spacing))
            if len(geometry) == 2 and not all(np.array_equal(a, b) for a, b in zip(*geometry)):
                common_reason = "exp_sim_geometry_mismatch"
            common = common_reason is None
        except (OSError, ValueError, KeyError, EOFError, BadZipFile, RuntimeError, CalledProcessError) as error:
            common, common_reason = None, f"unavailable receptor or density data ({type(error).__name__})"

    results = []
    for number, entry in enumerate(occurrences):
        parts = entry["components"]
        residues = []
        for part in parts:
            # 与 ChimeraX 使用的作者编号对应. 仅在 CIF 没有作者编号时使用 label 编号.
            seq = part["auth_seq_id"] if part["auth_seq_id"] != "" else part["label_seq_id"]
            residues.append({"chain": part["auth_asym_id"] or part["label_asym_id"], "number": int(seq),
                             "insertion": part["icode"], "name": part["ccd_id"], "label_asym_id": part["label_asym_id"]})
        code = parts[0]["ccd_id"]
        result = {"id": number, "name": "-".join(part["ccd_id"] for part in parts), "type_tag": entry["type_tag"],
                  "residues": residues, "eligible": False, "reason": None}
        results.append(result)
        if entry["type_tag"] != "small_molecule":
            result["reason"] = "not_original_small_molecule"
        elif entry["kind"] != "CCD" or entry["polymer_length"] != 1 or len(parts) != 1:
            result["reason"] = "not_single_residue_ccd"
        elif entry["is_covalent"]:
            result["reason"] = "covalent_occurrence"
        elif code in unavailable:
            result.update(eligible=None, reason=f"template: {unavailable[code]}")
        else:
            part = parts[0]
            seq = part["label_seq_id"] if part["label_seq_id"] is not None else part["auth_seq_id"]
            observed = residue_atoms[part["label_asym_id"], code, str(seq), part["icode"]]
            full = templates[code]
            raw_smiles = Chem.MolToSmiles(full)
            fragment = Chem.RemoveHs(full, sanitize=False)
            properties, names = _extract_atom_features(fragment, residue_id=part["index"], auto_name=False)
            features = np.array(properties, dtype=Atom)
            bonds = list(fragment.GetBonds())
            if observed.keys() - set(names):
                result.update(eligible=None, reason="unmatched_deposited_atom_names")
                continue
            if not np.isin(features["element"], LIGAND_ELEMENTS).all():
                result["reason"] = "template: unsupported_ligand_element"
                continue
            if 6 not in features["element"]:
                result["reason"] = "template: ligand_without_carbon"
                continue
            if any(bond.GetBondType() not in BOND_TYPES or bond.GetBondType() == BOND_TYPES[3] for bond in bonds):
                result["reason"] = "template: unsupported_ligand_bond"
                continue
            # 用模板重原子的形式电荷、七列手性标记及原键级重建图, 不从沉积坐标推断键.
            try:
                molecule = Chem.RWMol()
                for feature in features:
                    atom = Chem.Atom(int(feature["element"]))
                    atom.SetFormalCharge(int(feature["charge"]))
                    atom.SetChiralTag(CHIRAL_TYPES[int(feature["chirality"].argmax())])
                    molecule.AddAtom(atom)
                for bond in bonds:
                    molecule.AddBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondType())
                Chem.SanitizeMol(molecule)
                if Chem.MolFromSmiles(raw_smiles) is None:
                    result["reason"] = "template: invalid_template_smiles"
                    continue
            except (ValueError, RuntimeError) as error:
                result["reason"] = f"template: {error}"
                continue
            if common is not True:
                result.update(eligible=common, reason=f"pdb_assets: {common_reason}")
                continue
            # 同一 CCD 的不同拷贝可以缺失不同的重原子. 每行对应本实例的一个可见原子, 坐标单位为 Å.
            xyz = np.array([[het[i]["x"], het[i]["y"], het[i]["z"]] for i in observed.values()], dtype=np.float32)
            if len(observed) != len(names) or not np.isfinite(xyz).all():
                result["reason"] = "occurrence_assets: incomplete_deposited_heavy_atoms"
            else:
                result["eligible"] = True
    return results
