"""Step 7: conservation across the RHD.

A. Pairwise % identity between all aligned RHD sequences (trimmed alignment), ignoring
   positions where either sequence has a gap; heatmap ordered by the ML tree.
B. Per-column Shannon entropy and fraction of the most common residue, computed on the
   NF-kB/Rel sequences only (NFAT outgroup excluded), on the untrimmed MAFFT alignment,
   reported for columns where mouse RELA has a residue, numbered by mouse RELA (Q04207).
C. Structure mapping: compares conservation at mouse RELA residues that contact DNA or the
   dimer partner in experimental structures (PDBe-KB interface data) with all other RHD residues.
"""
import itertools, math, csv
from collections import Counter
import numpy as np, pandas as pd, matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import mannwhitneyu
from Bio import AlignIO, Phylo

# ---------- A. identity matrix ----------
aln = AlignIO.read("alignment/rhd_trimmed.fasta", "fasta")
tree = Phylo.read("phylogeny/rhd_tree.rooted.nwk", "newick")
order = [t.name for t in tree.get_terminals()]
seqs = {r.id: str(r.seq) for r in aln}
mat = pd.DataFrame(100.0, index=order, columns=order)
for a, b in itertools.combinations(order, 2):
    pairs = [(x, y) for x, y in zip(seqs[a], seqs[b]) if x != "-" and y != "-"]
    pid = 100 * sum(x == y for x, y in pairs) / len(pairs) if pairs else float("nan")
    mat.loc[a, b] = mat.loc[b, a] = pid
mat.round(1).to_csv("conservation/rhd_identity_matrix.csv")
plt.figure(figsize=(12, 10.5))
sns.heatmap(mat, cmap="viridis", vmin=0, vmax=100, square=True, xticklabels=True, yticklabels=True,
            cbar_kws={"label": "% identity (gap positions excluded)", "shrink": 0.7})
plt.xticks(fontsize=7); plt.yticks(fontsize=7)
plt.title(f"Pairwise identity of the Rel homology domain\n({len(order)} sequences, trimmed alignment of "
          f"{aln.get_alignment_length()} columns; rows/columns ordered by the ML tree)", fontsize=11)
plt.tight_layout(); plt.savefig("figures/fig3_rhd_identity_heatmap.png", dpi=300)
plt.savefig("figures/fig3_rhd_identity_heatmap.svg"); plt.close()

# ---------- B. per-position conservation ----------
full = AlignIO.read("alignment/rhd_aligned_mafft_linsi.fasta", "fasta")
ing = [r for r in full if not r.id.startswith("Out_")]
ref = next(r for r in full if r.id == "Mmus_RELA")
ref_start = 21 - 10  # Mmus_RELA RHD cut = Pfam start 21 minus the 10-residue margin -> residue 11
def entropy(col):
    res = [c for c in col if c != "-"]
    if not res: return float("nan")
    n = len(res); return -sum((k / n) * math.log2(k / n) for k in Counter(res).values())
rows, pos = [], ref_start - 1
for i in range(full.get_alignment_length()):
    if ref.seq[i] == "-": continue
    pos += 1
    col = [r.seq[i] for r in ing]
    res = [c for c in col if c != "-"]
    top, cnt = Counter(res).most_common(1)[0]
    rows.append({"aln_col": i + 1, "RELA_pos": pos, "RELA_res": ref.seq[i], "entropy": entropy(col),
                 "frac_top": cnt / len(col), "top_res": top, "gap_frac": 1 - len(res) / len(col)})
prof = pd.DataFrame(rows)
iface = {r["Residue_type"]: set(map(int, r["Residues (UniProt Q04207 numbering, mouse RELA)"].split(",")))
         for r in csv.DictReader(open("conservation/interface_residues_mouse_RELA_Q04207.tsv"), delimiter="\t")}
prof["DNA_contact"] = prof.RELA_pos.isin(iface["DNA"])
prof["dimer_contact"] = prof.RELA_pos.isin(iface["Dimer"])
prof.to_csv("conservation/rhd_conservation_profile.csv", index=False)

# ---------- C. interface vs rest ----------
other = prof[~prof.DNA_contact & ~prof.dimer_contact]
lines = []
for name, sub in (("DNA-contacting", prof[prof.DNA_contact]), ("Dimer interface", prof[prof.dimer_contact])):
    u = mannwhitneyu(sub.frac_top, other.frac_top, alternative="greater")
    lines.append(f"{name}: n={len(sub)}, mean fraction identical={sub.frac_top.mean():.2f}, "
                 f"mean entropy={sub.entropy.mean():.2f} bits; other RHD residues: n={len(other)}, "
                 f"mean fraction identical={other.frac_top.mean():.2f}, mean entropy={other.entropy.mean():.2f}; "
                 f"one-sided Mann-Whitney U p={u.pvalue:.2g}")
cons = prof[prof.frac_top >= 0.9]
lines.append(f"Columns where >=90% of the 34 NF-kB/Rel sequences share one residue: {len(cons)} of {len(prof)}")
# runs of conserved residues (window mean of frac_top)
prof["win"] = prof.frac_top.rolling(9, center=True, min_periods=5).mean()
top = prof.sort_values("win", ascending=False)
picked = []
for _, r in top.iterrows():
    if all(abs(r.RELA_pos - p) > 12 for p in picked): picked.append(int(r.RELA_pos))
    if len(picked) == 6: break
for p in sorted(picked):
    seg = prof[(prof.RELA_pos >= p - 4) & (prof.RELA_pos <= p + 4)]
    lines.append(f"Conserved window centred on RELA {p}: {''.join(seg.RELA_res)} (mean frac identical "
                 f"{seg.frac_top.mean():.2f}; DNA contacts {int(seg.DNA_contact.sum())}, dimer contacts {int(seg.dimer_contact.sum())})")
open("conservation/conservation_summary.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

fig, ax = plt.subplots(figsize=(13, 4.2))
ax.plot(prof.RELA_pos, prof.frac_top, color="#bbbbbb", lw=0.8, label="per residue")
ax.plot(prof.RELA_pos, prof.win, color="#1f3b73", lw=2, label="9-residue running mean")
d, m = prof[prof.DNA_contact], prof[prof.dimer_contact]
ax.scatter(d.RELA_pos, d.frac_top, s=18, color="#d62728", zorder=3, label="DNA contact (structures)")
ax.scatter(m.RELA_pos, m.frac_top, s=18, color="#2ca02c", marker="s", zorder=3, label="dimer-interface contact")
ax.axvspan(21, 186, color="#2a6fdb", alpha=0.07); ax.axvspan(195, 291, color="#7fb2f0", alpha=0.12)
ax.text(100, 1.06, "RHD N-terminal / DNA-binding (PF00554)", ha="center", fontsize=8)
ax.text(243, 1.06, "RHD C-terminal / dimerisation (PF16179)", ha="center", fontsize=8)
ax.set_ylim(0, 1.12); ax.set_xlim(prof.RELA_pos.min(), prof.RELA_pos.max())
ax.set_xlabel("Position in mouse RELA (Q04207)"); ax.set_ylabel("Fraction of sequences with the\nmost common residue")
ax.set_title("Per-position conservation of the RHD across 34 NF-κB/Rel proteins (11 species; NFAT outgroup excluded)", fontsize=11)
ax.legend(fontsize=7.5, loc="lower left", ncol=4, frameon=False)
plt.tight_layout(); plt.savefig("figures/fig4_rhd_conservation_profile.png", dpi=300)
plt.savefig("figures/fig4_rhd_conservation_profile.svg"); plt.close()

# ---------- C2. PyMOL script: colour PDB 1VKX chain A (mouse p65, Q04207 19-291, author
# numbering = UniProt numbering per the PDBe SIFTS mapping) by conservation ----------
pml = ["# Colour mouse p65 (chain A) in PDB 1VKX (p50/p65 heterodimer on the Ig-kB site) by RHD conservation.",
       "# Generated by scripts/conservation.py. Run in PyMOL: @conservation/color_1VKX_by_conservation.pml",
       "fetch 1vkx, async=0", "hide everything", "show cartoon", "color grey80, chain B",
       "color orange, chain C+D", "show sticks, chain C+D", "alter chain A, b=-1"]
for _, r in prof.iterrows():
    pml.append(f"alter chain A and resi {int(r.RELA_pos)}, b={r.frac_top:.3f}")
pml += ["spectrum b, white_blue, chain A and b > -0.5, minimum=0.3, maximum=1.0",
        "color yellow, chain A and b < -0.5",
        "orient", "set ray_opaque_background, 0",
        "# png figures/fig5_structure_conservation.png, width=2400, height=1800, dpi=300, ray=1"]
open("conservation/color_1VKX_by_conservation.pml", "w").write("\n".join(pml) + "\n")
