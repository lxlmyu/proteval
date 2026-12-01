# -*- coding: utf-8 -*-
"""刚体叠加：Kabsch 算法（基于 SVD 的最优旋转与平移）。"""

from typing import Optional, Tuple

import numpy as np


def kabsch_rotation(
    mobile: np.ndarray,
    target: np.ndarray,
    weights: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """计算最优旋转矩阵 R 及两组点的加权质心。

    最小化目标 sum_i w_i * ||R (p_i - c_m) - (q_i - c_t)||^2。
    返回 (R, c_m, c_t)，其中 R 满足 R @ (mobile - c_m) ≈ target - c_t。

    Parameters
    ----------
    mobile, target : (N, 3) 数组，两两对应。
    weights : (N,) 可选权重，默认为等权。
    """
    mobile = np.asarray(mobile, dtype=float)
    target = np.asarray(target, dtype=float)
    n = len(mobile)
    if weights is None:
        weights = np.ones(n, dtype=float)
    else:
        weights = np.asarray(weights, dtype=float)
    w = weights / weights.sum()

    cm = (mobile * w[:, None]).sum(axis=0)
    ct = (target * w[:, None]).sum(axis=0)
    mc = mobile - cm
    tc = target - ct

    # 协方差矩阵 H = sum_i w_i * mc_i ⊗ tc_i
    H = (mc * w[:, None]).T @ tc
    U, _, Vt = np.linalg.svd(H)

    # 修正为真旋转（去除反射），保证 det(R) = +1
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, cm, ct


def superimpose(
    mobile: np.ndarray,
    target: np.ndarray,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """将 mobile 最优叠加到 target 上，返回叠加后的坐标 (N, 3)。"""
    mobile = np.asarray(mobile, dtype=float)
    target = np.asarray(target, dtype=float)
    R, cm, ct = kabsch_rotation(mobile, target, weights)
    return (mobile - cm) @ R.T + ct
