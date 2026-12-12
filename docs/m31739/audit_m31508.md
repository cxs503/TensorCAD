# 交差审计 m31508 · GAP-CAD-T1-IGES-PIPE（IGES/STEP→水密网格进口管道）

审计单 m31739 · 审计人 board-audit · 2026-12-12 · 仓库 TensorCAD（main @ 1a0c800d，含 PR#1000 合并）

## 1. 案例介绍（被审对象）

m31508 是锚点 GAP-CAD-T1-IGES-PIPE 的第 4 轮返修（m18855 honest-FAIL → m18943 L1 → m31483 L3-reopened → m31508），
status=succeeded，PR#1000 已合并（commit d4a574b2）。交付物：

| 项 | 内容 |
|---|---|
| 代码 | `tensorcad/iges_pipe_cli.py`（242L CLI）、`tensorcad/geomquality/trim_mesh.py`（1547L `import_cad`）、`tensorcad/geometry.py:195`（`load_cad_geometry` 库入口） |
| 基准 | `benchmarks/CAD-T1-IGES-PIPE/`（case/spec/run/results/verdict/audit/README，7 文件 501 行） |
| 测试 | `tests/test_iges_pipe_gate.py`、`test_iges_trim_import.py`、`test_iges_symmetry_closure.py` |
| 报告 | tensor_reports id=31295（六段齐全） |
| 依赖 | `requirements-iges-pipe.lock`（管道本体 stdlib-only） |

算例：KCS 半宽船型 IGES（`work/assets/kcs.igs`，IGES 5.3，55 个 type-128 未修剪 B 样条曲面）。
独立复测包围盒：X −6.0..237.8 m（L≈243.8）、Y 0..16.11 m（半宽 ✓，KCS B=32.26/2=16.13）、Z −0.005..23.5 m（龙骨至甲板全深）。

## 2. 怎么做的（审计方法）

1. **取证**：读 mission result（tensor_dev_missions id=31508）、报告 id=31508/31295、PR#1000 diff、
   `benchmarks/CAD-T1-IGES-PIPE/*` 全部 7 文件、`git log -S "17671.28"` 溯源参考值。
2. **基准裁判**：`SELECT ... FROM tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-T1-IGES-PIPE'` → **0 行**（唯一 KCS 行属另一锚点 GAP-CAD-T1-BASELINE-FLEET）。
3. **独立复算**（m31739 工作树，main 头）：
   - `PYTHONPATH=. python3 benchmarks/CAD-T1-IGES-PIPE/run.py` → 体积 17671.4176 / 面积 8083.0511，与 results.json 逐位一致；
   - 三组测试重跑：6 + 12 + 7 passed（2 skipped, 1 xfailed）；
   - CLI 重跑：`python3 -m tensorcad.iges_pipe_cli work/assets/kcs.igs` → 55/55 面，但 CLI 自身标准门 **4/7 FAIL**（G3 自由边 803、G4 非流形 18、G6 单壳 20/0、G7 退化 8）；
   - 旧基准 `benchmarks/verified/iges_import/run_benchmark.py --panels 1,2,4,8,16` 重跑：series60_cb060 −1.517%、series60_cb065 −1.901%、kvlcc2_class −1.635%（均 <3%）、DTMB5415_gold_loft +240.15%（超差，面朝向局限已文档化）；
   - ONRT（`work/assets/onrt.igs`）导入 50.2 s 成功，但为模型尺度（体积 0.0041 m³），无基准案例、无参考值。
4. **判级**：按达标判断方案 L0–L5 逐级核（见 §5）。

## 3. 计算结果（审计复算数字，零手抄）

| 检查 | 记录值 | 审计复算 | 一致 |
|---|---|---|---|
| 体积 (m³) | 17671.4176 | 17671.4176 | ✓ |
| 面积 (m²) | 8083.0511 | 8083.0511 | ✓ |
| 体积"误差" | 0.0008% | 0.0008%（对自引用参考） | ✓（但见 §5 判读） |
| 面积"误差" | 0.0009% | 0.0009% | ✓ |
| 面读取 | 55/55 | 55/55 | ✓ |
| 自由边 | 803 | 803 | ✓ |
| 测试 | 6+11+7 passed | 6+12+7 passed（2 skip, 1 xfail） | ✓（全绿） |
| 旧基准 3 船 | −1.517/−1.901/−1.635% | 同值复现 | ✓ |

**参考值溯源（关键发现）**：`git log -S "17671.28"` 显示 17671.28204919142 首次出现于 commit 32dc75fe
（对称闭包单），即**管道自身前次输出的 signed_volume**；case.json 却标注 source="SVA Hamburg KCS dataset (full hull)"。
公开 KCS 排水量为 52030 m³（全船，baseline-fleet 审计已对 SVA 页面 sha256 验证），半船应为 26015 m³——
17671 两者皆非。图 1 给出对照。

## 4. 结果图

图 1（fig_volume_reference.png）：KCS 体积四值对照——公开全船 52030 / 半船期望 26015 / m31508"参考"17671.28 /
m31508 实测 17671.4176。"参考"与实测几乎重合、与公开值相差 2.9–66%，直观说明 0.0008% 是**复现性**数字而非**精度**数字。
（审计单为文档/后端核验任务，无场量云图；本图为审计证据图。）

## 5. 注意点（缺陷清单，按严重度）

1. **[高] 参考值自引用且误标**：0.0008%/0.0009% 是管道对自身前次输出的复现性，不是对外部真值的精度；
   case.json/README/报告三处均误标 "SVA Hamburg KCS dataset (full hull)"。
2. **[高] 基准裁判表空**：tensor_benchmark_cases 对锚点 GAP-CAD-T1-IGES-PIPE 0 行——任务指定的唯一裁判无案可裁。
3. **[高] repro_cmd 不可执行**：记录命令 `cd /root/tp-agent/work/m31508 && ...` 指向已删除工作树；
   run.py 存在 sys.path bug（`Path(__file__).parent.parent` 插入的是 `benchmarks` 目录而非仓库根）；
   本机 pip 安装的 tensorcad 指向死路径 /root/tp-agent/work/m31508，裸 `import tensorcad` 在 m31739 目录外即失败。
   审计以 `PYTHONPATH=.` 复现成功——管道本身确定可复现，但**记录在案的命令不是**。
4. **[中] 锚点验收"3 个真实 IGES 全过门"仅部分达成**：KCS 过（放宽判据：watertight=False、single_component=False；
   同一文件在 CLI 标准门下 4/7 FAIL）；KVLCC2 过（−1.635%<3%）；ONRT 可导入但无门无参考（且为模型尺度）。
5. **[中] 报告物理性错误**：报告称"半宽曲面积分产生全船排水量和湿表面积"——物理上不成立（半船积分至多为半船排水量，
   且 17671≠52030）；报告 KCS 参数 T=11.0 m、Cb=0.700 与公开值 T=10.8 m、Cb=0.6505 矛盾。
6. **[低] case.json 与 run.py 配置不一致**：case.json test_config.seam_tolerance=1e-3，run.py 硬编码 None（有注释说明，但 spec 未同步）。
7. **[低] 旧基准 DTMB5415_gold_loft +240.15%** 超差仍在（面朝向局限，已文档化，未修复）。

## 6. 误差判定（是否 <3%）

| 关键量 | 误差 | <3%? | 判读 |
|---|---|---|---|
| 体积 vs "参考" | 0.0008% | 是 | **无效判读**：参考自引用，非外部真值 |
| 面积 vs "参考" | 0.0009% | 是 | 同上 |
| 体积 vs 公开 KCS 全船 52030 | −66.0% | 否 | 开放补丁集（803 自由边、20 组件、0 闭壳）的散度积分非物理排水量，不可直接对标 |
| 体积 vs 半船期望 26015 | −32.1% | 否 | 同上；文件含米级真实缺口（前单审计：374 自由边中 368 为真缺口） |
| KVLCC2 体积 vs 解析 | −1.635% | 是 | 有效（外部解析参考，审计复现） |
| series60 cb060/cb065 vs 解析 | −1.517%/−1.901% | 是 | 有效（外部解析参考，审计复现） |
| DTMB5415_gold_loft vs 参考 | +240.15% | 否 | 超差，面朝向局限（已文档化） |

**结论**：m31508 交付了真实、可运行、测试全绿的独立功能（L2 扎实）并经库入口集成（L3，与 m31501 审计对同一代码库的
L3 判级一致；注意集成为 TensorCAD 库级而非主求解器/平台级，严格读法下为 L2）；但**基准验证（L4）不成立**——
参考自引用、裁判表空、repro_cmd 不可执行、3 文件门仅部分达成。判级 **L3**，锚点验收未全达，
建议返修方向：① 注册 tensor_benchmark_cases 行（外部参考：半船对称闭包后对 52030/2，或 KVLCC2/series60 解析值）；
② 修 run.py sys.path bug 并把 repro_cmd 改为仓库相对可执行形式；③ 补 ONRT 门（模型尺度参考）；④ 更正报告物理表述与 KCS 参数。
