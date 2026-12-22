# phase_field_branching — 分枝形態形成フェーズフィールド（2D / 3D）

分枝形態形成フェーズフィールド（2 場、半陰的拡散）。2D と 3D をサブディレクトリに分けています。

| ディレクトリ | 内容 |
|---|---|
| [`2d/`](2d/phase_field_branching.md) | 2D 円＋摂動からの分枝。ギャラリー生成・テストが参照する本体。 |
| [`3d/`](3d/phase_field_branching_3d.md) | 3D 球＋摂動。シャープ界面解析、GPU 半陰解法、ε 走査、移動度ゲート。 |

## 実行

2D:

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_branching/2d
python3 phase_field_branching.py
```

3D:

```bash
cd python/1_continuous_scheme/1_1_diffusion_term/phase_field/phase_field_branching/3d
python3 phase_field_branching_3d.py --bench
python3 phase_field_branching_3d_eps_scan.py
python3 phase_field_branching_3d_mobility.py
```
