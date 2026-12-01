# -*- coding: utf-8 -*-
"""蛋白质结构相似性评价指标。

实现：RMSD、TM-score、GDT-TS、GDT-HA、lDDT，以及统一的 evaluate 入口。
"""

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .structure import Structure
from .superposition import kabsch_rotation, superimpose


def common_ca(reference: Structure, model: Structure) -> Tuple[np.ndarray, np.ndarray]:
    """按 (链, 残基序号) 对齐两个结构，返回公共残基的 Cα 坐标数组。"""
    def build(s: Structure):
        mapping = {}
        for chain in s.chains:
            for r in chain.residues:
                a = r.atom("CA")
                if a is not None:
                    mapping[(chain.chain_id, r.seq_id)] = a.coord
        return mapping

    d1 = build(reference)
    d2 = build(model)
    keys = sorted(k for k in d1 if k in d2)
    ref = np.array([d1[k] for k in keys])
    mod = np.array([d2[k] for k in keys])
    return ref, mod


def rmsd(
    reference: np.ndarray,
    model: np.ndarray,
    superimpose_first: bool = True,
) -> float:
    """均方根偏差（RMSD）。默认先做最优叠加，返回叠加后的 RMSD（单位 Å）。"""
    ref = np.asarray(reference, dtype=float)
    mod = np.asarray(model, dtype=float)
    if len(ref) == 0:
        return float("nan")
    if superimpose_first:
        aligned = superimpose(mod, ref)
    else:
        aligned = mod
    diff = aligned - ref
    return float(np.sqrt((diff ** 2).sum(axis=1).mean()))


def tm_score(
    reference: np.ndarray,
    model: np.ndarray,
    reference_length: Optional[int] = None,
) -> Tuple[float, float]:
    """TM-score（序列已对齐版本）。

    采用 d0 = 1.24 * cbrt(L - 15) - 1.8 的长度归一化，并以 TM-score 核
    ``1 / (1 + (d/d0)^2)`` 为权重迭代叠加，返回 (TM-score, 叠加后 RMSD)。
    """
    ref = np.asarray(reference, dtype=float)
    mod = np.asarray(model, dtype=float)
    n = len(ref)
    if n == 0:
        return 0.0, float("nan")

    L = reference_length if reference_length is not None else n
    if L <= 15:
        d0 = 0.5
    else:
        d0 = 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8
    if d0 < 0.5:
        d0 = 0.5

    weights = np.ones(n, dtype=float)
    aligned = mod.copy()
    for _ in range(3):
        aligned = superimpose(mod, ref, weights)
        dist = np.linalg.norm(aligned - ref, axis=1)
        weights = 1.0 / (1.0 + (dist / d0) ** 2)

    dist = np.linalg.norm(aligned - ref, axis=1)
    tm = float(weights.sum() / L)
    rmsd_val = float(np.sqrt((dist ** 2).mean()))
    return tm, rmsd_val


def _gdt(
    reference: np.ndarray,
    model: np.ndarray,
    thresholds: Sequence[float],
) -> float:
    """GDT 通用实现：对每个阈值迭代寻找最大匹配子集并重新叠加。"""
    ref = np.asarray(reference, dtype=float)
    mod = np.asarray(model, dtype=float)
    n = len(ref)
    if n == 0:
        return 0.0

    scores: List[float] = []
    for t in thresholds:
        subset = np.arange(n)
        for _ in range(5):
            if len(subset) < 2:
                break
            R, cm, ct = kabsch_rotation(mod[subset], ref[subset])
            aligned = (mod - cm) @ R.T + ct
            dist = np.linalg.norm(aligned - ref, axis=1)
            new_subset = np.where(dist <= t)[0]
            if len(new_subset) == len(subset) and np.array_equal(new_subset, subset):
                subset = new_subset
                break
            subset = new_subset
        scores.append(len(subset) / n)
    return float(np.mean(scores))


def gdt_ts(reference: np.ndarray, model: np.ndarray) -> float:
    """GDT-TS：阈值 1、2、4、8 Å。"""
    return _gdt(reference, model, (1.0, 2.0, 4.0, 8.0))


def gdt_ha(reference: np.ndarray, model: np.ndarray) -> float:
    """GDT-HA：阈值 0.5、1、2、4 Å（高精度版）。"""
    return _gdt(reference, model, (0.5, 1.0, 2.0, 4.0))


def lddt(
    reference: np.ndarray,
    model: np.ndarray,
    radius: float = 15.0,
    thresholds: Sequence[float] = (0.5, 1.0, 2.0, 4.0),
) -> float:
    """局部距离差异测试（lDDT）。

    对参考结构中半径 radius 内的残基对，比较参考与模型距离，统计在容差
    thresholds 内保持一致的残基对比例，逐残基平均后再取均值。
    """
    ref = np.asarray(reference, dtype=float)
    mod = np.asarray(model, dtype=float)
    n = len(ref)
    if n < 2:
        return 0.0

    dr = np.linalg.norm(ref[:, None, :] - ref[None, :, :], axis=2)
    dp = np.linalg.norm(mod[:, None, :] - mod[None, :, :], axis=2)
    np.fill_diagonal(dr, np.inf)
    neighbor = dr < radius
    count = neighbor.sum(axis=1)
    valid = count > 0
    if not valid.any():
        return 0.0

    per_res = np.zeros(n)
    for t in thresholds:
        preserved = np.abs(dr - dp) < t
        frac = (preserved & neighbor).sum(axis=1) / np.maximum(count, 1)
        per_res += frac
    per_res /= len(thresholds)
    return float(per_res[valid].mean())


def evaluate(reference: Structure, model: Structure) -> Dict[str, float]:
    """对两个结构（已按序列对齐）一次性计算全部评价指标。"""
    ref, mod = common_ca(reference, model)
    tm, tm_rmsd = tm_score(ref, mod, reference_length=len(ref))
    return {
        "n_residues": len(ref),
        "rmsd": rmsd(ref, mod),
        "tm_score": tm,
        "tm_rmsd": tm_rmsd,
        "gdt_ts": gdt_ts(ref, mod),
        "gdt_ha": gdt_ha(ref, mod),
        "lddt": lddt(ref, mod),
    }
