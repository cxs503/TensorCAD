# JBC 设计吃水处的型值表覆盖与排水积分

取公开 OpenHull 船体型值表中的 41 个站位，站距 7 m，从尾垂线到首垂线共 280 m。采用全尺度、直立、左右对称船体，设计吃水 16.5 m，最大半宽 22.5 m。源文件的最低水线为 0.825 m，龙骨层的 41 个半宽及尾垂线上另 15 个水下半宽均未知。读取程序只取数值数组。公开型值来源记录了艏球截面受未处理裁剪边界影响。[型值表](https://github.com/5777-wq/OpenHull/blob/b1daa4d621cad63c6f254c960ec1c9231a239b04/examples/data/jbc_dense_offsets.npz) · [提取方法与局限](https://github.com/5777-wq/OpenHull/commit/b421b71565e32eeac1b33e523a482e2e1a4eee9a)

对于四个角上半宽为 y₁…y₄ 的网格，双线性插值的左右舷总体积为 Δx Δz (y₁+y₂+y₃+y₄)/2。每个顶点的权重均为正，分别把所有缺测半宽设为 0 和 22.5 m，可得到该插值模型的两个极值。求解器按节点累积，回归另按单元直接积分。已知解析体 y=xz 的非均匀网格对照同时检验镜像因子和缺失顶点权重。

| 量 | 数值 |
|---|---:|
| 两垂线间的双线性体积范围 | 177,908.05 至 185,054.61 m³ |
| 龙骨层缺测造成的区间宽度 | 5,197.50 m³ |
| 龙骨以上尾站缺测造成的区间宽度 | 1,949.06 m³ |
| 设计水线面面积，梯形 / Simpson | 11,782.39 / 11,800.89 m² |
| NMRI 全船设计排水体积 | 178,369.9 m³ |

区间端点相对独立全船参考为 −0.259% 和 +3.748%。本区间仅覆盖固定型值及给定半宽约束下的缺测不确定性。垂线外体积、采样与裁剪误差仍需用原始几何单独检验，全船 1% 排水体积目标继续保留。[独立参考与单位](README.md) · [量化结果](offset-coverage.json)

从 TensorCAD 仓库根目录运行。下面的获取命令使用 GitHub CLI 和 base64，回归会重新检查输入 SHA-256。

```bash
gh api 'repos/5777-wq/OpenHull/contents/examples/data/jbc_dense_offsets.npz?ref=b1daa4d621cad63c6f254c960ec1c9231a239b04' --jq .content | base64 -d > jbc_dense_offsets.npz
export PYTHONPATH=.
python -m pytest -q tests/test_offset_loft.py
python tools/baseline_fleet/verify_jbc_offset_coverage.py jbc_dense_offsets.npz --check-against docs/benchmarks/jbc-design-scale/offset-coverage.json
```

[用公开剖面点进一步约束龙骨层](KEEL-SECTION-SUPPORT.md)
