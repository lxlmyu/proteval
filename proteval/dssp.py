# -*- coding: utf-8 -*-
"""基于氢键的蛋白质二级结构判定（简化的 DSSP 算法）。

氢键能量采用 Kabsch-Sander 静电近似：
    E = 0.084 * 332 * (1/r_ON + 1/r_CH - 1/r_OH - 1/r_CN)
当 E < -0.5 kcal/mol 时认为形成氢键。酰胺氢 H 由前一残基 C、当前残基 N、CA
所确定的肽平面估算。

与标准 DSSP 的两点差异（简化说明）：
1. 仅考虑序列上相距 |i-j| >= 2 的残基对，避免把相邻残基（共价肽键两侧的
   C=O 与 N-H，其 C···N 为共价键长）误判为氢键。
2. β 折叠采用 "beta 桥 → 梯子(ladder) → 链段" 的简化聚类，而非逐残基判定。
"""

from typing import Dict, List, Optional, Tuple

import numpy as np

from .structure import Structure

_AMIDE_DIST = 1.01  # N-H 键长（Å）
_HBOND_THRESHOLD = -0.5  # kcal/mol


def _h_position(N: np.ndarray, CA: np.ndarray, C_prev: np.ndarray) -> np.ndarray:
    """估算酰胺氢 H 的位置：在 N 与 (CA, C_prev) 反向的角平分线方向上。"""
    u = CA - N
    v = C_prev - N
    u = u / np.linalg.norm(u)
    v = v / np.linalg.norm(v)
    direction = u + v
    direction = direction / np.linalg.norm(direction)
    return N - direction * _AMIDE_DIST


def _bond_energy(O: np.ndarray, C: np.ndarray, N: np.ndarray, H: np.ndarray) -> float:
    """计算 CO 基团与 NH 基团之间的 Kabsch-Sander 氢键能量。"""
    rON = np.linalg.norm(O - N)
    rCH = np.linalg.norm(C - H)
    rOH = np.linalg.norm(O - H)
    rCN = np.linalg.norm(C - N)
    if min(rON, rCH, rOH, rCN) < 1e-6:
        return 0.0
    return 0.084 * 332.0 * (1.0 / rON + 1.0 / rCH - 1.0 / rOH - 1.0 / rCN)


def _compute_hbonds(
    residues, backbone: Dict[str, np.ndarray]
) -> List[List[bool]]:
    """计算氢键矩阵 hb[i][j]，True 表示 CO(i) 与 NH(j) 形成氢键。"""
    n = len(residues)
    N = backbone["N"]
    CA = backbone["CA"]
    C = backbone["C"]
    O = backbone["O"]

    H = [None] * n
    for j in range(1, n):
        if not (np.isnan(N[j]).any() or np.isnan(CA[j]).any()
                or np.isnan(C[j - 1]).any()):
            H[j] = _h_position(N[j], CA[j], C[j - 1])

    hb = [[False] * n for _ in range(n)]
    for i in range(n):
        if np.isnan(C[i]).any() or np.isnan(O[i]).any():
            continue
        for j in range(n):
            # 排除自身与相邻残基（相邻残基的 C(i) 与 N(i±1) 为共价键）
            if abs(i - j) <= 1 or H[j] is None or np.isnan(N[j]).any():
                continue
            if _bond_energy(O[i], C[i], N[j], H[j]) < _HBOND_THRESHOLD:
                hb[i][j] = True
    return hb


def _mark_runs(
    ss: List[str],
    turn: List[bool],
    gap: int,
    min_run: int,
    symbol: str,
) -> None:
    """把满足连续 turn 的片段标记为 symbol（默认覆盖尚未分类的残基）。"""
    n = len(ss)
    i = 0
    while i < n:
        if turn[i]:
            start = i
            while i < n and turn[i]:
                i += 1
            end = i
            if end - start >= min_run:
                for r in range(start, min(end + gap, n)):
                    if ss[r] == "C":
                        ss[r] = symbol
        else:
            i += 1


def assign_secondary_structure(structure: Structure) -> Tuple[List[str], str]:
    """返回 (每个残基的二级结构符号列表, 对应单字母序列)。

    符号含义：H=α螺旋，G=3_10 螺旋，I=π 螺旋，E=β折叠，T=转角，C=无规卷曲。
    """
    residues = structure.residues()
    n = len(residues)
    if n == 0:
        return [], ""

    backbone = structure.backbone_coords(("N", "CA", "C", "O"))
    hb = _compute_hbonds(residues, backbone)

    ss = ["C"] * n
    turn3 = [False] * n
    turn4 = [False] * n
    turn5 = [False] * n
    for i in range(n):
        for k, arr in ((3, turn3), (4, turn4), (5, turn5)):
            j = i + k
            if j < n and (hb[i][j] or hb[j][i]):
                arr[i] = True

    # 螺旋：优先判定
    _mark_runs(ss, turn4, 4, 4, "H")   # α螺旋
    _mark_runs(ss, turn3, 3, 3, "G")   # 3_10 螺旋
    _mark_runs(ss, turn5, 5, 4, "I")   # π 螺旋

    # β折叠：beta 桥 -> 序列聚类成 ladder -> 整段链标记为 E
    bridges = set()
    for i in range(n):
        for j in range(n):
            if abs(j - i) >= 5 and (hb[i][j] or hb[j][i]):
                bridges.add(i)
                bridges.add(j)
    clusters: List[List[int]] = []
    for idx in sorted(bridges):
        if clusters and idx - clusters[-1][-1] <= 2:
            clusters[-1].append(idx)
        else:
            clusters.append([idx])
    for cl in clusters:
        if len(cl) >= 2 and cl[-1] - cl[0] + 1 >= 3:
            for r in range(cl[0], cl[-1] + 1):
                if ss[r] == "C":
                    ss[r] = "E"

    # 转角：孤立的 n-turn
    for i in range(n):
        if ss[i] == "C":
            for k, arr in ((3, turn3), (4, turn4), (5, turn5)):
                if arr[i] or (i - k >= 0 and arr[i - k]):
                    ss[i] = "T"
                    break

    return ss, structure.sequence()
