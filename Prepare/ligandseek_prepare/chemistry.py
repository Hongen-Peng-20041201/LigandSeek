"""将用户原始 SMILES 处理为模型身份. prepare_smiles 返回精确字符串或 None, 模块入口按输入顺序读写 JSON 数组.

普通输入与手写的新配体共用单组分字典 (CCD) 的字符串处理. 内部测评有完整结构时, 另由 AdaLigand 处理支链组分.
"""

from __future__ import annotations

import json
import sys

from rdkit import Chem


# 该集合只用于记录 has_metal; 代码不会据此删除金属、筛除分子或改变 SMILES.
METAL_ATOMIC_NUMBERS = frozenset(
    [3, 4, 11, 12, 13, 19, 20]
    + list(range(21, 32))
    + [37, 38]
    + list(range(39, 51))
    + [55, 56]
    + list(range(57, 84))
    + [87, 88]
    + list(range(89, 113))
)


def format_error(error: BaseException) -> str:
    """把异常压成适合 JSONL 与普通日志的单行文字, 同时保留异常类型."""

    detail = str(error).replace("\r", " ").replace("\n", " ").strip()
    return f"{type(error).__name__}: {detail}"


def _molecule_to_smiles(
    molecule: Chem.Mol,
) -> tuple[str | None, dict[str, object]]:
    """生成 canonical non-isomeric SMILES, 并完整记录 RDKit 转换事实.

    函数先复制输入分子, 所以 ``Chem.SanitizeMol`` 不会修改调用者持有的对象.
    sanitize 失败后仍分别尝试 isomeric 与 non-isomeric 两次 ``MolToSmiles``, 各自捕获异常.
    只要 non-isomeric 调用得到非空字符串, 该字符串仍可进入语言模型.

    返回值:
        第一个位置是 ``model_smiles: str | None``; 成功得到非空 canonical non-isomeric SMILES 时为字符串, 否则为 ``None``.
        第二个位置是 ``diagnostics: dict[str, object]``, 包含以下只记录事实、不参与筛选的字段:

        sanitize_error: sanitize 异常; 成功时为 ``None``.
        isomeric_smiles: canonical isomeric SMILES; 生成失败或为空时为 ``None``.
        isomeric_smiles_error: isomeric ``MolToSmiles`` 异常; 成功时为 ``None``.
        model_smiles_error: non-isomeric ``MolToSmiles`` 异常; 成功时为 ``None``.
        stereo_removed: 两种非空 SMILES 是否不同; 任一缺失时为 ``None``.
        chemistry.atom_count: 当前 RDKit 分子的原子数.
        chemistry.fragment_count: RDKit 识别的断开片段数; 统计失败时为 ``None``.
        chemistry.fragment_count_error: 片段统计异常; 成功时为 ``None``.
        chemistry.has_disconnected_components: 片段数大于一时为 ``True``; 片段数未知时为 ``None``.
        chemistry.has_metal: 是否含 ``METAL_ATOMIC_NUMBERS`` 中的原子.
        chemistry.charged_atom_count: 形式电荷不为零的原子数.
        chemistry.total_formal_charge: 所有原子形式电荷的代数和.
    """

    working = Chem.Mol(molecule)
    try:
        Chem.SanitizeMol(working)
        sanitize_error = None
    except Exception as error:
        sanitize_error = format_error(error)

    # isomeric_smiles 只用于记录立体信息是否会改变字符串, 不作为本项目模型输入.
    try:
        isomeric_smiles = Chem.MolToSmiles(
            working,
            canonical=True,
            isomericSmiles=True,
        )
    except Exception as error:
        isomeric_smiles = None
        isomeric_error = format_error(error)
    else:
        isomeric_smiles = isomeric_smiles or None
        isomeric_error = None

    # model_smiles 作为准备后的身份字符串, 下游直接读取.
    try:
        model_smiles = Chem.MolToSmiles(
            working,
            canonical=True,
            isomericSmiles=False,
        )
    except Exception as error:
        model_smiles = None
        model_error = format_error(error)
    else:
        model_smiles = model_smiles or None
        model_error = None

    atoms = list(working.GetAtoms())
    try:
        fragment_count = len(Chem.GetMolFrags(working))
        fragment_error = None
    except Exception as error:
        fragment_count = None
        fragment_error = format_error(error)

    diagnostics: dict[str, object] = {
        "sanitize_error": sanitize_error,
        "isomeric_smiles": isomeric_smiles,
        "isomeric_smiles_error": isomeric_error,
        "model_smiles_error": model_error,
        "stereo_removed": (
            isomeric_smiles != model_smiles
            if isomeric_smiles is not None and model_smiles is not None
            else None
        ),
        "chemistry": {
            "atom_count": len(atoms),
            "fragment_count": fragment_count,
            "fragment_count_error": fragment_error,
            "has_disconnected_components": (
                fragment_count > 1 if fragment_count is not None else None
            ),
            "has_metal": any(
                atom.GetAtomicNum() in METAL_ATOMIC_NUMBERS for atom in atoms
            ),
            "charged_atom_count": sum(atom.GetFormalCharge() != 0 for atom in atoms),
            "total_formal_charge": sum(atom.GetFormalCharge() for atom in atoms),
        },
    }
    return model_smiles, diagnostics


def _prepare_ccd(raw_smiles_value: str) -> tuple[str | None, str, dict[str, object]]:
    """转换单组分字典 (CCD) 或用户输入的原始 SMILES. 空白输入返回 None, 非空原文在解析或规范化失败时保留.

    - raw_smiles_value: 原始字符串, 如 "[H]OCC". 不预先删除显式氢, 不把已完成化学准备的模型字符串送回本函数.
    - smiles: 准备后的非空字符串或 None.
    - smiles_source: 返回给结构实例的来源标记 "ccd". 纯文本调用只取 smiles.
    - diagnostics: 原文 raw_smiles、解析错误 rdkit_parse_error 及已执行的转换诊断. 回退原文时 used_raw_smiles 为 True.
    """
    raw_smiles = raw_smiles_value.strip()
    smiles_source = "ccd"
    if not raw_smiles:
        smiles = None
        diagnostics: dict[str, object] = {
            "raw_smiles": "",
            "rdkit_parse_error": None,
            "error": "ValueError: LigandObject.smiles 是空字符串",
        }
    else:
        try:
            ccd_molecule = Chem.MolFromSmiles(raw_smiles, sanitize=False)
        except Exception as error:
            ccd_molecule = None
            parse_error = format_error(error)
        else:
            parse_error = (
                None if ccd_molecule is not None else "RDKit returned None"
            )

        if ccd_molecule is None:
            # 宽口径: RDKit 没有建图时, 官方 tokenizer 仍可自行尝试这个非空原文.
            smiles = raw_smiles
            diagnostics = {
                "raw_smiles": raw_smiles,
                "rdkit_parse_error": parse_error,
                "used_raw_smiles": True,
            }
        else:
            smiles, diagnostics = _molecule_to_smiles(ccd_molecule)
            diagnostics["raw_smiles"] = raw_smiles
            diagnostics["rdkit_parse_error"] = parse_error
            if smiles is None:
                smiles = raw_smiles
                diagnostics["used_raw_smiles"] = True
    return smiles, smiles_source, diagnostics


# ================================================================================================


def prepare_smiles(text: str) -> str | None:
    """按训练时的单组分规则处理一次用户原文, 不需要模板文件或参考结构.

    - text: 原始字符串, 如 "[H]OCC". 显式氢由原始写法决定, 不额外补氢.
    - 返回值: 模型使用的非立体规范 SMILES. 解析或转换失败时沿用去除首尾空白的非空原文, 空白输入返回 None.
    """
    smiles, _, _ = _prepare_ccd(text)
    return smiles


if __name__ == "__main__":
    # (S,) -> (S,), 每条原文对应一个字符串或 null. 由调用方根据任务决定是否合并相同的身份.
    print(json.dumps([prepare_smiles(text) for text in json.load(sys.stdin)]))
