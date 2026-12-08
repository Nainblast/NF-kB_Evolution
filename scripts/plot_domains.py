"""Figure 1: domain architecture, one row per protein, drawn to scale.
Input: domains/domain_coordinates_pfam39.tsv (Pfam 39.0 + SMART death domains from InterPro 111.0)
       domains/domain_summary.tsv (lengths, class)
"""
import csv
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

COL = {"RHD_DNA_bind": "#2a6fdb", "RHD_dimer": "#7fb2f0", "Ank": "#e8a33d", "Ank_2": "#e8a33d",
       "Death": "#c0392b", "DEATH": "#c0392b", "RelB_leu_zip": "#6c9a3b", "RelB_transactiv": "#a8c97f"}
LAB = {"RHD_DNA_bind": "RHD, DNA-binding (PF00554)", "RHD_dimer": "RHD, dimerisation (PF16179)",
       "Ank_2": "Ankyrin repeats (PF12796/PF00023)", "Death": "Death domain (PF00531/SM00005)",
       "RelB_leu_zip": "RelB leucine zipper (PF16180)", "RelB_transactiv": "RelB transactivation (PF16181)"}
summ = list(csv.DictReader(open("domains/domain_summary.tsv"), delimiter="\t"))
doms = {}
for r in csv.DictReader(open("domains/domain_coordinates_pfam39.tsv"), delimiter="\t"):
    if r["Name"] == "Ank" and float(r["Evalue"]) > 1:   # drop weak single-repeat hits
        continue
    doms.setdefault(r["Label"], []).append(r)

fig, ax = plt.subplots(figsize=(11, 13))
n = len(summ)
for i, r in enumerate(summ):
    y = n - i
    L = int(r["Length_aa"])
    ax.plot([0, L], [y, y], color="#555", lw=1.2, zorder=1)
    for d in doms.get(r["Label"], []):
        s, e = int(d["Start"]), int(d["End"])
        ax.add_patch(Rectangle((s, y - 0.3), e - s, 0.6,
                                    fc=COL.get(d["Name"], "#999"), ec="black", lw=0.4, zorder=2))
    ax.text(-20, y, r["Label"].replace("_", " "), ha="right", va="center", fontsize=8.5)
    ax.text(L + 15, y, f'{L} aa  ·  {r["Class_assignment"].split(" (")[0]}', va="center", fontsize=7, color="#444")
ax.set_xlim(-170, 1420); ax.set_ylim(0.3, n + 0.8)
ax.set_yticks([]); ax.set_xlabel("Position (amino acids)")
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.legend(handles=[Patch(fc=COL[k], ec="black", label=v) for k, v in LAB.items()],
          loc="upper center", bbox_to_anchor=(0.5, -0.04), ncol=3, fontsize=8, frameon=False)
ax.set_title("Domain architecture of NF-κB/Rel proteins and the NFAT outgroup\n"
             "(38 proteins, 11 species + human NFATC1–4; InterPro 111.0 / Pfam 39.0 precomputed matches)",
             fontsize=11)
plt.tight_layout()
plt.savefig("figures/fig1_domain_architecture.png", dpi=300)
plt.savefig("figures/fig1_domain_architecture.svg")
print("saved figures/fig1_domain_architecture.png")
