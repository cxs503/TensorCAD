# 公开剖面中的龙骨采样如何约束 JBC 排水体积？

在全尺度、直立、左右对称条件下，将日本散货船 JBC 的两垂线间 280 m 分为 40 段，设计吃水为 16.5 m，最大半宽为 22.5 m。型值表最低水线是 0.825 m。但同一公开文件还保存了 41 个站位的剖面点，可以直接检查 z=0 处的横坐标。

逐站只取高度恰为 0 m 的点。只要该点属于有效船壳截面，该站龙骨处的最外半宽就至少等于观测到的最大半宽。重复坐标只取最大值一次。没有点的三站在 x=0、7 和 280 m，沿用 [0,22.5] m 的约束；尾站龙骨以上的缺测也沿用原区间。此处采用已知摘要的 OpenHull 截面采样，原提取记录注明艏球存在未处理的裁剪边界。

| 指标 | 较宽区间 | 加入龙骨采样后 |
|---|---:|---:|
| 下界 (m³) | 177,908.05 | 181,355.86 |
| 上界 (m³) | 185,054.61 | 185,054.61 |
| 下界相对全船参考 | −0.259% | +1.674% |

38 个站位提供龙骨采样，使两垂线间双线性体积下界增加 3,447.82 m³，上界保持为 185,054.61 m³。新下界 181,355.86 m³ 比 NMRI 全船参考 178,369.9 m³ 高 1.674%，已经超出 1% 目标。按这些截面约束，仅补齐其余缺失半宽不能消除偏差；单独增加垂线外的非负体积也不能降低下界。这一判断以采样点有效、单位正确和双线性插值为前提，尚待原始裁剪几何核验。

体积用两种方法核对。第一种按每个型值点在相邻单元的权重累积，第二种显式填入上下限并逐单元按四角均值积分。两次复算结果逐字节相同。

[逐站半宽约束与体积结果](keel-section-support.json) · [全船参考、单位及来源](README.md)

[公开型值与剖面数据](https://github.com/5777-wq/OpenHull/blob/b1daa4d621cad63c6f254c960ec1c9231a239b04/examples/data/jbc_dense_offsets.npz) · [截面提取方法与裁剪限制](https://github.com/5777-wq/OpenHull/commit/b421b71565e32eeac1b33e523a482e2e1a4eee9a)

### 复算

```sh
gh api 'repos/5777-wq/OpenHull/contents/examples/data/jbc_dense_offsets.npz?ref=b1daa4d621cad63c6f254c960ec1c9231a239b04' --jq .content | base64 -d > /tmp/jbc_dense_offsets.npz
export PYTHONPATH=.
python tools/baseline_fleet/verify_jbc_keel_support.py /tmp/jbc_dense_offsets.npz > /tmp/keel-section-support.json
diff -u docs/benchmarks/jbc-design-scale/keel-section-support.json /tmp/keel-section-support.json
python -m pytest -q tests/test_offset_loft.py
```

[抽稀站点后，排水体积为什么更接近参考？](STATION-SPACING.md)
