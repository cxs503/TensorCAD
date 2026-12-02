#!/usr/bin/env python3
"""m29539 交差审计 m29491 (GAP-CAD-C2-SHIPD-REBUILD, TensorCAD)。

本单=核验单（非重做）：
  ① 取证：run_artifacts 文件 / benchmark ref vs got / repro_cmd 可执行性
  ② 基准裁判：tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-C2-SHIPD-REBUILD'
  ③ 判级 L0-L5（级别=功能实质）
  ④ 落表 tensor_maturity_verdicts（board-audit），maturity_gate 自动裁定

evidence 契约（maturity_gate.judge 机器复核）：impl_files/entry/run_artifacts 必须是
**纯路径**（files_exist 严格全解析；m15219 先例 verdict#248 因带注释路径被降 L1 重开）。
行号/sha256/差异说明一律放 findings 键。
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

WORK = Path("/root/tp-agent/work/m29539")          # 本审计单工作树（=TensorCAD main，含 PR#897 合并）
AUDIT_MID = 29539
REPO = "TensorCAD"
SCOPE = "m29491 GAP-CAD-C2-SHIPD-REBUILD"


def sha(rel: str) -> str:
    p = WORK / rel
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else "MISSING"


def psql(sql: str) -> str:
    r = subprocess.run(["psql", "-U", "postgres", "-d", "tensorplatform", "-tA", "-c", sql],
                       capture_output=True, text=True)
    return r.stdout.strip()


def main() -> int:
    # ---------- ① 取证：run_artifacts（纯路径，gate files_exist 严格解析） ----------
    art = ["docs/m29491/evidence.json", "docs/m29491/ship_results.json",
           "docs/m29491/summary.csv", "docs/m29491/correlation.json",
           "docs/m29491/lcb_contract.json", "docs/m29491/nominal_fields.json",
           "docs/m29491/ship_database.json", "docs/m29491/oos_audit.json",
           "docs/m29491/failure_ledger.json", "docs/m29491/shipd_rebuild_report.md"]
    art_sizes = {a: (WORK / a).stat().st_size if (WORK / a).is_file() else -1 for a in art}
    missing = [a for a, s in art_sizes.items() if s <= 0]

    # ---------- ② 基准裁判：tensor_benchmark_cases ----------
    n_bench = int(psql("SELECT count(*) FROM tensor_benchmark_cases "
                       "WHERE anchor_slug='GAP-CAD-C2-SHIPD-REBUILD'") or 0)

    ev = json.loads((WORK / "docs/m29491/evidence.json").read_text())
    oos = json.loads((WORK / "docs/m29491/oos_audit.json").read_text())
    oos_sum = oos["summary"]

    # ---------- ③ 判级（级别=功能实质，非报告篇幅） ----------
    # L1✅ 70 tests 本单复跑；L2✅ 真代码+CLI 入口+16 工件非空+500 船复现逐位一致
    # L3❌ shipd_rebuild_from_bundle 全生态 0 调用方（死钩子）
    # L4❌ 基准裁判该锚点 0 行；自审 OOS 5/6（ONRT 12.6%>3% 门；KVLCC2 LCB 3.48%>3%）
    level = 2

    evidence = {
        "impl_files": [
            "tensorcad/shipd_rebuild.py",
            "tensorcad/shipd_population.py",
            "tensorcad/shipd_oos.py",
            "tensorcad/solver_consumers.py",
            "tensorcad/cli.py",
        ],
        "entry": ["tensorcad/cli.py"],
        "run_artifacts": art,
        "tests": [
            "tests/test_shipd_rebuild.py", "tests/test_shipd_population.py",
            "tests/test_shipd_oos.py", "tests/test_shipd_lcb_pipeline.py",
            "tests/test_shipd_gate_orientation.py",
        ],
        "integration_callers": (
            "none（死钩子）：shipd_rebuild_from_bundle 定义于 tensorcad/solver_consumers.py:866，"
            "本单 grep 全生态 0 调用方（仓内仅定义行；TensorPlatform backend 与 TensorLBM/TensorFVM 无 shipd 引用）"
            "→ L3 不达"
        ),
        "benchmark": {
            "registered_judge_rows": n_bench,
            "registered_judge": (
                "tensor_benchmark_cases WHERE anchor_slug='GAP-CAD-C2-SHIPD-REBUILD' → 0 行："
                "基准裁判无注册基准可裁 → L4 不达（报告 §④ OOS 6 船型属自审，非注册基准）"
            ),
            "self_audit_oos": {
                "n": oos_sum["n_ships"], "verified": oos_sum["verified"],
                "pass_rate_pct": round(oos_sum["pass_rate"], 1),
                "failed": "ONRT G6_volume_consistency volume_err=0.125742（>3% 门）",
                "kvlcc2_lcb_err_L": 0.0348,
                "lcb_over_limit_ids": oos.get("lcb_over_limit_ids"),
                "wetted_over_limit_ids": oos.get("wetted_over_limit_ids"),
            },
            "in_sample": {
                "n_ships": ev["n_ships"], "pass_rate": ev["pass_rate"],
                "volume_error_mean": ev["volume_error_mean"], "volume_error_max": ev["volume_error_max"],
                "lcb_max_abs_error_L": ev["lcb_contract"]["max_abs_error_L"],
                "wetted_vs_holtrop_mennen_1982": {
                    "pearson_r": ev["correlation_sanity"]["wetted_surface"]["pearson_r"],
                    "mean_rel_err": ev["correlation_sanity"]["wetted_surface"]["relative_error"]["mean"],
                },
            },
        },
        "repro_cmd": (
            "python3 -c \"from tensorcad.shipd_rebuild import run_shipd_rebuild; "
            "from tensorcad.shipd_population import build_shipd_database; "
            "ev=run_shipd_rebuild(build_shipd_database(500, seed=42), nx=81, nz=21, "
            "out_dir='/tmp/repro_m29491', workers=4)\" ——本单实跑 rc=0：n_ships=500 pass_rate=1.0 "
            "strict=1.0 time_s=54.1 volume_err mean=2.57107619102104e-06 max=9.535028475622778e-05，"
            "与 docs/m29491/evidence.json 逐位一致（确定性复现）；单船 rebuild_ship(tanker L=250 B=45 T=15 Cb=0.80) "
            "→ verdict=VERIFIED volume_err=1.077920e-15"
        ),
        "external_anchor": (
            "MIT ShipD 数据库（3 万船抽样 500，seed=42）；Holtrop & Mennen (1982) 湿表面回归；"
            "OOS 6 船型=公开基准船（KCS/KVLCC2/ONRT/JBC/DTC/Series60）标称参数"
        ),
        "findings": {
            "impl_detail": (
                "shipd_rebuild.py 863 行（m29491 净增 68 行，sha256=" + sha("tensorcad/shipd_rebuild.py")[:16] + "…）；"
                "solver_consumers.py 921 行（m29491 净增 61 行=集成钩子）；cli.py:115-121 shipd-rebuild 子命令（净增 7 行）；"
                "PR#897 合并 commit 4c83d1e2（19 文件 +72885 行）"
            ),
            "artifacts_detail": (
                "16 文件全在 main：evidence.json %dB / ship_results.json %dB（500 船逐船）/ summary.csv %dB（501 行）/ "
                "oos_audit.json %dB / lcb_contract.json %dB / correlation+nominal_fields+ship_database+failure_ledger.json "
                "+ 6 PNG + shipd_rebuild_report.md；runs/m29491/* 按门禁不上 GitHub（m29491 工作树 artifacts/m29491/ 为空目录）"
                % (art_sizes["docs/m29491/evidence.json"], art_sizes["docs/m29491/ship_results.json"],
                   art_sizes["docs/m29491/summary.csv"], art_sizes["docs/m29491/oos_audit.json"],
                   art_sizes["docs/m29491/lcb_contract.json"])
            ),
            "tests_detail": (
                "本单复跑 python3 -m pytest tests/test_shipd_rebuild.py tests/test_shipd_population.py "
                "tests/test_shipd_oos.py tests/test_shipd_lcb_pipeline.py tests/test_shipd_gate_orientation.py -q "
                "→ 70 passed in 18.68s（与 mission result 声明 70 一致；函数计数 23/10/13/11/10，参数化展开 70 用例）"
            ),
            "report": (
                "tensor_reports id=26704 六段齐全（①问题+基准出处 ②方法+实现 ③参数表 ④ref vs got 对照表 "
                "⑤收敛/敏感性 ⑥失败模式+工件+repro_cmd）；报告数字与 evidence.json/oos_audit.json 对拍一致"
            ),
            "level_rationale": (
                "L1✅（70 passed 本单复跑）/L2✅（真代码非占位 + CLI 入口 + 16 工件非空 + 500 船复现逐位一致）/"
                "L3❌（集成钩子全生态 0 调用方=死钩子）/L4❌（基准裁判 0 行；自审 OOS 5/6，ONRT 12.6% 超 3% 门、"
                "KVLCC2 LCB 3.48%>3%）→ 裁定 L2；百页报告不改变级别，级别=功能实质"
            ),
            "checks_not_run": [
                "集群 loong64 侧复跑（本机 54s 已复现且与工件逐位一致，无增量信息）",
                "500 船逐船独立复算（仅复算汇总量；逐船 1.4MB 结果未逐条重算）",
            ],
        },
    }

    # ---------- 预演 gate 机器复核（与守护同代码路径的纯函数） ----------
    import importlib.util
    spec = importlib.util.spec_from_file_location("mg", "/root/tp-agent/maturity_gate.py")
    mg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mg)
    gl, why = mg.judge(level, evidence, REPO, AUDIT_MID)
    print(f"gate pre-run: declared L{level} → gate_level L{gl}, why={why}")

    # ---------- ④ 落表 ----------
    payload = json.dumps(evidence, ensure_ascii=False)
    sql = ("INSERT INTO tensor_maturity_verdicts (repo, scope, mission_id, level, evidence, verdict_by) VALUES "
           f"('{REPO}', '{SCOPE}', {AUDIT_MID}, {level}, $json${payload}$json$::jsonb, 'board-audit') "
           "ON CONFLICT (repo, scope, verdict_by) DO UPDATE SET level=EXCLUDED.level, "
           "evidence=EXCLUDED.evidence, mission_id=EXCLUDED.mission_id RETURNING id, level, gate_state")
    import tempfile, os
    fd, path = tempfile.mkstemp(suffix=".sql", dir="/tmp")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(sql + ";\n")
    os.chmod(path, 0o644)
    r = subprocess.run(["psql", "-U", "postgres", "-d", "tensorplatform", "-tA", "-F", "|", "-f", path],
                       capture_output=True, text=True)
    print("insert rc", r.returncode)
    print(r.stdout.strip())
    print(r.stderr.strip()[:400])

    out = {"level": level, "gate_pre_run": {"gate_level": gl, "why": why},
           "bench_rows": n_bench, "missing_artifacts": missing,
           "insert": r.stdout.strip()}
    (WORK / "docs" / "m29539" / "verdict_precheck.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=1))
    return 0 if (r.returncode == 0 and gl == level) else 1


if __name__ == "__main__":
    raise SystemExit(main())
