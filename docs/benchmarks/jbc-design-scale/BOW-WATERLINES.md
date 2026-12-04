# JBC 船首型值积分与密集水线为何相差？

采用公开 OpenHull 文件中的 20 条水线，比较全尺度 JBC 船首 x=252–279 m、z=0.825–16.5 m 的局部体积。所有水线均覆盖这一共同区间。采用直立对称船体，两舷镜像，垂向分层保持不变。这个局部比较不需要假定龙骨、尾站或垂线外的形状。

逐段裁剪原水线折线至 252 m 和 279 m，再积分两舷半宽；同时以闭合多边形的鞋带公式核对面积。对型值表的 7 m 和 28 m 站距分别按直线插值到边界。然后在相同的裁剪节点上从密集水线重新取值，计算连接这些节点造成的体积差。余项是同一组节点上型值表与水线折线的半宽差，包含右边界取值方式的影响。

| 主站距 | 型值表体积 (m³) | 密集水线重采样体积 (m³) | 连直线的变化 (m³) | 节点半宽差贡献 (m³) | 合计 (m³) |
|---:|---:|---:|---:|---:|---:|
| 7 m | 12,834.09 | 11,465.81 | -79.24 | +1,368.28 | +1,289.04 |
| 28 m | 11,540.78 | 10,239.62 | -1,305.43 | +1,301.16 | -4.27 |

密集水线积分为 11,545.05 m³。28 m 型值表的总差只有 −4.27 m³，两个分量却各超过 1,300 m³，且方向相反。7 m 型值表高出 1,289.04 m³，主要差异来自节点半宽。设计水线 z=16.5 m 处，密集、7 m 型值和 28 m 型值对应面积依次为 745.67、835.74、716.04 m²。以上三条路线来自同一公开几何，水线提取已知受艏球裁剪影响，密集路线用于交叉检查。全船独立参考仍为 178,369.9 m³；局部结果不能直接替代全船排水量。

两次复算结果逐字节相同，既有龙骨回归数据复算一致。

[逐层水线面积和体积](bow-waterlines.json) · [全船基准与物理单位](README.md)

[公开型值与水线](https://github.com/5777-wq/OpenHull/blob/b1daa4d621cad63c6f254c960ec1c9231a239b04/examples/data/jbc_dense_offsets.npz) · [裁剪限制](https://github.com/5777-wq/OpenHull/commit/b421b71565e32eeac1b33e523a482e2e1a4eee9a)

### 复算

```sh
gh api 'repos/5777-wq/OpenHull/contents/examples/data/jbc_dense_offsets.npz?ref=b1daa4d621cad63c6f254c960ec1c9231a239b04' --jq .content | base64 -d > /tmp/jbc_dense_offsets.npz
export PYTHONPATH=. OPENBLAS_NUM_THREADS=1
python tools/baseline_fleet/verify_jbc_bow_waterlines.py /tmp/jbc_dense_offsets.npz > /tmp/bow-waterlines.json
diff -u docs/benchmarks/jbc-design-scale/bow-waterlines.json /tmp/bow-waterlines.json
python -m pytest -q tests/test_offset_loft.py tests/test_jbc_station_spacing.py tests/test_jbc_waterline_strip.py
```

[型值表与水线站位半宽的逐点比较](STATION-ORDINATES.md)
