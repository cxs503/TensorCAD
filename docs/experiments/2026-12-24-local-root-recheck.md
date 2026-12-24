# Executed local root recheck

2026-12-24. PyTorch 2.10.0+cpu, float64. GitHub clone failed DNS; the sphere_segment algorithm was manually transcribed from commit 9404ecba65f7333a26446d818a459028eb050612 into a standalone local script. This is not a package test or CI result.

Segments (-2,y,0) to (2,y,0), radius 1, center zero; central difference h=1e-7. Analytic derivative -1/(4 sqrt(1-y^2)).

| y | q | AD | FD | surface residual |
|---|---|---|---|---|
|0|0.25|-0.25|-0.250000000007|0|
|0.8|0.35|-0.416666666667|-0.416666666725|2.22e-16|
|0.999|0.488822455547|-5.59156801053|-5.59156802082|2.22e-16|

All three assertions passed: valid root, absolute AD vs analytic error <1e-9, relative FD vs analytic error <1e-6. No CUDA, package import, LBM, or drag validation claimed.
