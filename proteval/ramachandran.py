# -*- coding: utf-8 -*-
"""蛋白质骨架二面角（φ/ψ）计算与 Ramachandran 分析。"""

from typing import List, Optional, Tuple

import numpy as np

from .structure import Structure


def dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray,
             p3: np.ndarray) -> float:
    """计算四点 p0-p1-p2-p3 的二面角，返回角度（度，范围 -180~180）。"""
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def ramachandran_angles(structure: Structure) -> Tuple[List[Optional[float]], List[Optional[float]]]:
    """计算每个残基的 (φ, ψ) 角，首尾残基缺失相应角度时返回 None。"""
    residues = structure.residues()
    n = len(residues)
    bb = structure.backbone_coords(("N", "CA", "C"))
    N, CA, C = bb["N"], bb["CA"], bb["C"]

    phis: List[Optional[float]] = [None] * n
    psis: List[Optional[float]] = [None] * n
    for i in range(n):
        # φ_i = C(i-1) - N(i) - CA(i) - C(i)
        if i > 0 and not (np.isnan(C[i - 1]).any() or np.isnan(N[i]).any()
                          or np.isnan(CA[i]).any() or np.isnan(C[i]).any()):
            phis[i] = dihedral(C[i - 1], N[i], CA[i], C[i])
        # ψ_i = N(i) - CA(i) - C(i) - N(i+1)
        if i < n - 1 and not (np.isnan(N[i]).any() or np.isnan(CA[i]).any()
                              or np.isnan(C[i]).any() or np.isnan(N[i + 1]).any()):
            psis[i] = dihedral(N[i], CA[i], C[i], N[i + 1])
    return phis, psis


def classify(phi: Optional[float], psi: Optional[float]) -> str:
    """按简化的 Ramachandran 分区对 (φ, ψ) 进行分类。"""
    if phi is None or psi is None:
        return "未定义"
    if -160 <= phi <= -20 and -100 <= psi <= 20:
        return "α螺旋区"
    if -180 <= phi <= -40 and 80 <= psi <= 180:
        return "β折叠区"
    if 20 <= phi <= 160 and -20 <= psi <= 160:
        return "左手螺旋区"
    return "不允许区"


def statistics(structure: Structure) -> dict:
    """统计各 Ramachandran 分区中的残基比例。"""
    phis, psis = ramachandran_angles(structure)
    counter = {"α螺旋区": 0, "β折叠区": 0, "左手螺旋区": 0, "不允许区": 0, "未定义": 0}
    for phi, psi in zip(phis, psis):
        counter[classify(phi, psi)] += 1
    total = len(phis) or 1
    return {k: v / total for k, v in counter.items()}
