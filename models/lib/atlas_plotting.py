"""
Atlas-wide defaults for scalar heatmaps (matplotlib 組み込みカラーマップ名のみ使用).

方針
  - **ヒートマップ（``imshow`` / ``contourf``）**: すべて ``viridis``（matplotlib 標準の紫→黄）
  - [0,1] 格子・占有率・二値マスク: ``gray``（``heatmap="binary"``）
  - 位相角など周期量の scatter: ``twilight``（``phase=True``）

関数は ``matplotlib.axes.Axes`` の ``imshow`` / ``contourf`` にキーワードを足す薄いラッパ。
``cmap`` を明示した場合はそれを優先する。
"""
from __future__ import annotations

from typing import Any, Literal

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

# --- 組み込み名（文字列）のみ。rcParams 変更に依存しない ---
SCALAR_CMAP = "viridis"
DIVERGING_CMAP = "viridis"  # 符号付き場もヒートマップは viridis に統一
BINARY_CMAP = "gray"
# 位相など周期量の scatter 用（matplotlib 組み込みの循環カラーマップ）
PHASE_CMAP = "twilight"

HeatmapKind = Literal["scalar", "diverging", "binary"]


def cmap_for(kind: HeatmapKind) -> str:
    if kind == "diverging":
        return DIVERGING_CMAP
    if kind == "binary":
        return BINARY_CMAP
    return SCALAR_CMAP


def atlas_imshow(
    ax: Axes,
    data: np.ndarray | Any,
    *,
    heatmap: HeatmapKind = "scalar",
    **kwargs: Any,
) -> Any:
    """``ax.imshow``。未指定なら ``cmap`` と ``origin`` を補う。"""
    kw = dict(kwargs)
    if "cmap" not in kw:
        kw["cmap"] = cmap_for(heatmap)
    kw.setdefault("origin", "lower")
    return ax.imshow(data, **kw)


def atlas_contourf(
    ax: Axes,
    *args: Any,
    heatmap: HeatmapKind = "scalar",
    **kwargs: Any,
) -> Any:
    """``ax.contourf``。未指定なら ``cmap`` を補う。"""
    kw = dict(kwargs)
    if "cmap" not in kw:
        kw["cmap"] = cmap_for(heatmap)
    return ax.contourf(*args, **kw)


def atlas_scalar_mappable(
    norm: Normalize,
    *,
    heatmap: HeatmapKind = "scalar",
    cmap: str | None = None,
) -> ScalarMappable:
    """カラーバー用 ``ScalarMappable``（組み込み Colormap 名）。"""
    cm = cmap if cmap is not None else cmap_for(heatmap)
    return ScalarMappable(norm=norm, cmap=cm)


def atlas_line_colors(n: int, *, heatmap: HeatmapKind = "scalar") -> np.ndarray:
    """時系列オーバーレイ等用の RGBA 配列（長さ n）。"""
    n = max(int(n), 1)
    cmap = plt.get_cmap(cmap_for(heatmap))
    return cmap(np.linspace(0.0, 1.0, n))


def atlas_tab_colors(n: int) -> list[tuple[float, float, float, float]]:
    """離散ラベル用に ``tab10`` から n 色（RGBA）。"""
    cmap = plt.get_cmap("tab10")
    return [cmap(i % 10) for i in range(max(n, 1))]


def atlas_scatter(
    ax: Axes,
    x: Any,
    y: Any,
    c: Any,
    *,
    phase: bool = False,
    heatmap: HeatmapKind = "scalar",
    **kwargs: Any,
) -> Any:
    """``ax.scatter``。位相角なら ``phase=True`` で ``twilight``。"""
    kw = dict(kwargs)
    if phase:
        kw.setdefault("cmap", PHASE_CMAP)
    elif "cmap" not in kw:
        kw["cmap"] = cmap_for(heatmap)
    return ax.scatter(x, y, c=c, **kw)
