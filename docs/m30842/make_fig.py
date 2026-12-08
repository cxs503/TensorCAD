"""m30842 R1 review figure: reviewer-generated convergence ladder from rerun data."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

res = json.load(open("/tmp/repro_check/result.json"))
m = {x["name"]: x for x in res["metrics"]}
ref_it = 1.2857142857142856
ref_il = 49.999999999999986
grids = ["81x21", "161x41", "321x81"]

s_it = m["transverse_waterplane_inertia"]["samples"]
s_il = m["longitudinal_waterplane_inertia"]["samples"]
e_it = [abs(g - ref_it) / ref_it for g in s_it]
e_il = [abs(g - ref_il) / ref_il for g in s_il]

fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
ax[0].semilogy(grids, e_it, "o-", label="I_T (transverse)")
ax[0].semilogy(grids, e_il, "s-", label="I_L (longitudinal)")
ax[0].axhline(0.02, color="r", ls="--", label="tol 2%")
ax[0].set_xlabel("grid (stations x waterlines)")
ax[0].set_ylabel("|rel err| vs closed form")
ax[0].set_title("R1 rerun: 3-rung convergence (m30842)")
ax[0].legend(fontsize=8)
ax[0].grid(alpha=0.3)

ax[1].plot(grids, s_it, "o-", label="I_T got")
ax[1].axhline(ref_it, color="k", ls="--", label="I_T ref = 4LB$^3$/105")
ax[1].set_xlabel("grid")
ax[1].set_ylabel("m$^4$")
ax[1].set_title("I_T ladder")
ax[1].legend(fontsize=8)
ax[1].grid(alpha=0.3)

fig.tight_layout()
fig.savefig("docs/m30842/convergence_r1.png", dpi=110)
print("saved docs/m30842/convergence_r1.png")
