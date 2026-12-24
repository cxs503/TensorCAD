# Sphere gradient preliminary check — 2026-12-24

Source algorithm: `tensorcad/neural/tensor_sphere_reference.py` on PR #1051, head 7ef949c14abc551142ba227a905281a96275a166. Local run used a manually transcribed equivalent algorithm, not a checkout or the repository pytest suite. This is preliminary evidence only.

Environment: PyTorch 2.10.0+cpu, float64, CUDA unavailable. Sphere radius 1, center origin, segment from (-2,b,0) to (2,b,0), centered finite difference h=1e-7. All three torch.testing.assert_close comparisons passed with rtol=1e-5, atol=1e-8.

| b | q | AD | FD | relative error |
|---|---|---|---|---|
| 0 | 0.25 | -0.25 | -0.2500000000071889 | 2.8755664516211255e-11 |
| 0.8 | 0.3500000000000001 | -0.41666666666666696 | -0.4166666667249075 | 1.3977725643599106e-10 |
| 0.999 | 0.4888224555469469 | -5.591568010532809 | -5.591568020824056 | 1.8404939269871504e-9 |

Blockers: Warp not installed; local pip install warp-lang==1.9.1 returned no matching distribution from the configured package source. This does not establish upstream package availability. No CUDA device. GitHub workflow run lookup for the above head returned no runs for push or pull_request. No Warp, GPU, full-suite or physical solver acceptance claimed.

Next: execute exact PR checkout with optional dependencies on a capable runner; verify upstream API and license, run CPU and GPU gates separately, publish logs and hardware metadata. Do not merge based on this precheck alone.
