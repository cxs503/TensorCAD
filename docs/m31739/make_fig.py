"""m31739 audit figure: KCS volume reference provenance.

Shows why the m31508 benchmark 'reference' (17671.28 m3) is self-referential:
it matches neither the published full-hull KCS displacement (52030 m3, SVA
Hamburg, sha256-verified page cached by the baseline-fleet audit) nor the
half-hull expectation (26015 m3 = 52030/2).  It is the pipeline's own prior
output (commit 32dc75fe, signed_volume=17671.28204919142).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

labels = [
    "Published KCS full hull\n(SVA Hamburg, 52030 m3)",
    "Half-hull expectation\n(52030/2 = 26015 m3)",
    "m31508 'reference'\n(17671.28 m3, labelled 'SVA full hull')",
    "m31508 got\n(17671.4176 m3, open patch set)",
]
vals = [52030.0, 26015.0, 17671.28, 17671.4176]
colors = ["#2a7f2a", "#7fb2e5", "#d9534f", "#f0ad4e"]

fig, ax = plt.subplots(figsize=(8.5, 4.6))
bars = ax.bar(range(len(vals)), vals, color=colors, width=0.62)
for i, (b, v) in enumerate(zip(bars, vals)):
    ax.annotate(f"{v:,.2f}", (b.get_x() + b.get_width() / 2, v),
                ha="center", va="bottom", fontsize=9)
ax.set_xticks(range(len(vals)))
ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("Volume (m$^3$)")
ax.set_title("KCS volume: published truth vs m31508 benchmark reference\n"
             "(audit m31739: reference is the pipeline's own prior output, not a published value)",
             fontsize=10)
ax.grid(axis="y", alpha=0.3)
ax.set_ylim(0, 58000)
fig.tight_layout()
fig.savefig("docs/m31739/fig_volume_reference.png", dpi=140)
print("saved docs/m31739/fig_volume_reference.png")
