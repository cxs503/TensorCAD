# JBC 浸水站位半宽的取样口径

复查船艏局部体积误差中的节点半宽项。采用固定版本 OpenHull 文件的全尺度米制数据。以公开型值表为比较基线，在同文件的水线折线上求两种读数。第一种在站位处线性插值，重合纵坐标处取较大半宽。第二种取以站位为中心的闭区间内最大半宽，区间半径由相邻站位间距 7 m 的一半确定。逐段线性曲线的最大值在原顶点或裁剪端点取得。

取设计吃水 16.5 m 以下（含设计水线）的 20 条水线，只比较型值有限且整个区间得到折线覆盖的站位。差值为折线读数减去表值，每对站位和水线等权。数值单位均为 m。

| 区域 | 样本数 | 中心平均差 | 区间最大值平均差 | 中心 RMS 差 | 区间最大值 RMS 差 |
|---|---:|---:|---:|---:|---:|
| 全部可比站位 | 765 | −0.3829 | +0.0492 | 0.7541 | 0.1247 |
| 船艏 x=252–273 m | 80 | −1.3978 | +0.2340 | 1.5258 | 0.3170 |

区间读数在这批数据中更接近表值，船艏仍有最高 0.7412 m 的绝对差。两种表示来自同一文件，原型值表的生成规则和真实船体误差仍待独立几何验证。已有的船艏积分采用点值；将区间最大值直接当作站点值会改变积分的物理含义。

[逐站逐水线读数及误差统计](station-ordinates.json) · [船艏体积与节点误差](BOW-WATERLINES.md) · [公开参考输入](https://github.com/5777-wq/OpenHull/blob/b1daa4d621cad63c6f254c960ec1c9231a239b04/examples/data/jbc_dense_offsets.npz)

## 复现和回归

在安装项目与测试依赖的 TensorCAD 仓库根目录运行。程序校验输入 SHA-256，两次计算的 JSON 逐字节一致。解析跳变和裁剪端点的手算用例包含在下列 25 项通过的测试中。

```sh
gh api 'repos/5777-wq/OpenHull/contents/examples/data/jbc_dense_offsets.npz?ref=b1daa4d621cad63c6f254c960ec1c9231a239b04' --jq .content | base64 -d > /tmp/jbc.npz
export PYTHONPATH=.:src OPENBLAS_NUM_THREADS=1
python tools/baseline_fleet/verify_jbc_station_ordinates.py /tmp/jbc.npz > /tmp/ordinates.json
diff -u docs/benchmarks/jbc-design-scale/station-ordinates.json /tmp/ordinates.json
python -m pytest -q tests/test_jbc_station_ordinates.py tests/test_jbc_waterline_strip.py tests/test_jbc_station_spacing.py tests/test_offset_loft.py
```
