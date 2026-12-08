"""Independent reviewer check (m30842): re-derive Wigley n=m=2 waterplane inertia
refs WITHOUT touching tensorcad code, then compare to spec refs and rerun got."""
import json, math

L, B = 10.0, 1.5

# --- 1. closed forms (my own derivation, see report) ---
IT_cf = 4.0 * L * B**3 / 105.0
IL_cf = B * L**3 / 30.0

# --- 2. my own composite-Simpson quadrature of analytic half-breadth ---
# y(x) = (B/2)*(1 - (2x/L)^2), x in [-L/2, L/2]
# I_T = (2/3) * int y^3 dx ;  I_L = int 2*y*x^2 dx  (symmetric, CoF at midship)
def y(x):
    return 0.5 * B * (1.0 - (2.0 * x / L) ** 2)

def simpson(f, a, b, n):
    assert n % 2 == 0
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += f(a + i * h) * (4 if i % 2 else 2)
    return s * h / 3.0

IT_q = (2.0 / 3.0) * simpson(lambda x: y(x) ** 3, -L / 2, L / 2, 20000)
IL_q = simpson(lambda x: 2.0 * y(x) * x * x, -L / 2, L / 2, 20000)

# --- 3. compare to spec refs ---
spec = json.load(open("benchmarks/CAD-WIGLEY-WP-INERTIA-LADDER/spec.json"))
ref = spec["acceptance"]["reference"]
ref_it, ref_il = ref["transverse_waterplane_inertia"], ref["longitudinal_waterplane_inertia"]

# --- 4. rerun got (finest rung) + rel errors + monotonicity ---
res = json.load(open("/tmp/repro_check/result.json"))
m = {x["name"]: x for x in res["metrics"]}
got_it = m["transverse_waterplane_inertia"]["value"]
got_il = m["longitudinal_waterplane_inertia"]["value"]
s_it = m["transverse_waterplane_inertia"]["samples"]
s_il = m["longitudinal_waterplane_inertia"]["samples"]

rel = lambda g, r: abs(g - r) / abs(r)
out = {
    "closed_form": {"I_T": IT_cf, "I_L": IL_cf},
    "my_simpson": {"I_T": IT_q, "I_L": IL_q},
    "spec_ref": {"I_T": ref_it, "I_L": ref_il},
    "ref_vs_cf_rel": {"I_T": rel(ref_it, IT_cf), "I_L": rel(ref_il, IL_cf)},
    "ref_vs_my_simpson_rel": {"I_T": rel(ref_it, IT_q), "I_L": rel(ref_il, IL_q)},
    "rerun_got_finest": {"I_T": got_it, "I_L": got_il},
    "rel_error_finest": {"I_T": rel(got_it, ref_it), "I_L": rel(got_il, ref_il)},
    "tolerance": 0.02,
    "pass_tol": rel(got_it, ref_it) <= 0.02 and rel(got_il, ref_il) <= 0.02,
    "monotonic_IT": all(abs(s_it[i] - ref_it) > abs(s_it[i + 1] - ref_it) for i in range(2)),
    "monotonic_IL": all(abs(s_il[i] - ref_il) > abs(s_il[i + 1] - ref_il) for i in range(2)),
    "ladder_IT": s_it, "ladder_IL": s_il,
}
print(json.dumps(out, indent=1))
json.dump(out, open("docs/m30842/indep_check.json", "w"), indent=1)
