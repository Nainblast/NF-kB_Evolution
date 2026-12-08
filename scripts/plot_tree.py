"""Figure 2: rooted RHD tree with lineage colours, a class strip and support values.

Roots the IQ-TREE tree on the NFAT outgroup clade, writes phylogeny/<name>.rooted.nwk,
and draws figures/fig2_rhd_tree.png. Internal labels are 'SH-aLRT/UFBoot'.
Usage: python scripts/plot_tree.py phylogeny/rhd_tree.treefile figures/fig2_rhd_tree [title]
"""
import sys, csv, re
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from Bio import Phylo

treefile, out = sys.argv[1], sys.argv[2]
title = sys.argv[3] if len(sys.argv) > 3 else "Maximum-likelihood tree of the Rel homology domain"
tree = Phylo.read(treefile, "newick")
# move support labels from names to confidence
# Support values belong to branches (bipartitions), not nodes. Biopython's re-rooting
# does not move node labels along the re-rooted path, so store each label by its
# bipartition (tip set) and re-attach it after rooting.
ALL = frozenset(t.name for t in tree.get_terminals())
support = {}
for c in tree.find_clades():
    if not c.is_terminal():
        if c.name and c is not tree.root:
            tips = frozenset(t.name for t in c.get_terminals())
            support[tips] = c.name
            support[ALL - tips] = c.name
        c.name = None
nfat = [t for t in tree.get_terminals() if t.name.startswith("Out_")]
tree.root_with_outgroup("Hsap_NFKB1")  # temporary ingroup root so the NFAT set forms a clade
tree.root_with_outgroup(tree.common_ancestor(nfat))
# Biopython leaves a 3-way root (ingroup, part of NFAT, rest of NFAT); make it a
# bifurcating root: ingroup vs one NFAT clade, splitting the long branch in half.
from Bio.Phylo.BaseTree import Clade
kids = tree.root.clades
ing = [k for k in kids if not any(t.name.startswith("Out_") for t in k.get_terminals())]
outg = [k for k in kids if k not in ing]
if len(kids) == 3 and len(ing) == 1:
    half = (ing[0].branch_length or 0) / 2
    ing[0].branch_length = half
    nf = Clade(branch_length=half, clades=outg)
    tree.root.clades = [ing[0], nf]
for c in tree.find_clades():
    c.comment = None
    if not c.is_terminal() and c is not tree.root:
        c.comment = support.get(frozenset(t.name for t in c.get_terminals()))
if len(tree.root.clades) == 2: tree.root.clades[1].comment = None  # same split as the ingroup branch
tree.ladderize(reverse=True)
for c in tree.find_clades():
    if not c.is_terminal(): c.name = c.comment
saved_comments = {id(c): c.comment for c in tree.find_clades()}
for c in tree.find_clades(): c.comment = None
Phylo.write(tree, treefile.replace(".treefile", ".rooted.nwk"), "newick")
for c in tree.find_clades():
    if not c.is_terminal(): c.name = None
    c.comment = saved_comments[id(c)]

LIN = {"Hsap": ("vertebrate", "#1f77b4"), "Mmus": ("vertebrate", "#1f77b4"), "Ggal": ("vertebrate", "#1f77b4"),
       "Xtro": ("vertebrate", "#1f77b4"), "Drer": ("vertebrate", "#1f77b4"),
       "Bflo": ("invertebrate chordate", "#17becf"), "Spur": ("echinoderm", "#2ca02c"),
       "Dmel": ("insect", "#ff7f0e"), "Nvec": ("cnidarian", "#9467bd"), "Aque": ("sponge", "#8c564b"),
       "Out": ("outgroup (human NFAT)", "#7f7f7f")}
cls = {r["Label"]: r["Class_assignment"] for r in csv.DictReader(open("domains/domain_summary.tsv"), delimiter="\t")}
def cls_col(c):
    if c.startswith("class I-like") or c == "class I": return "#d62728", "class I (ankyrin repeats)"
    if c.startswith("class II"): return "#1f77b4", "class II (no ankyrin repeats)"
    if c.startswith("outgroup"): return "#bbbbbb", "outgroup"
    return "#e7ba52", "unclear (RHD only)"

# The ingroup-NFAT branch is very long (~3.7 subst/site); shorten it for drawing only
# (the .rooted.nwk written above keeps the true lengths) and mark the break.
root_len = sum((k.branch_length or 0) for k in tree.root.clades)
for k in tree.root.clades: k.branch_length = 0.1
fig, ax = plt.subplots(figsize=(11, 12))
def lab(c):
    return None
Phylo.draw(tree, axes=ax, do_show=False, label_func=lambda c: None, show_confidence=False)
# support labels
xs = {id(c): x for c, x in tree.depths().items()}
ys = {}
terms = tree.get_terminals()
for i, t in enumerate(terms): ys[id(t)] = i + 1
def ypos(c):
    if id(c) in ys: return ys[id(c)]
    ys[id(c)] = (ypos(c.clades[0]) + ypos(c.clades[-1])) / 2; return ys[id(c)]
ypos(tree.root)
maxx = max(xs.values())
for c in tree.find_clades():
    if c.is_terminal():
        sp = c.name.split("_")[0]
        ax.text(xs[id(c)] + maxx * 0.01, ys[id(c)], c.name.replace("_", " "), va="center", fontsize=8.5, color=LIN[sp][1])
        col, _ = cls_col(cls.get(c.name, ""))
        ax.add_patch(plt.Rectangle((maxx * 1.20, ys[id(c)] - 0.4), maxx * 0.03, 0.8, color=col, clip_on=False))
    elif c.comment and c is not tree.root:
        m = re.match(r"([\d.]+)/([\d.]+)", c.comment)
        if m:
            sh, uf = float(m.group(1)), float(m.group(2))
            strong = sh >= 80 and uf >= 95
            ax.text(xs[id(c)] - maxx * 0.005, ys[id(c)] - 0.35, f"{sh:g}/{uf:g}", ha="right", va="bottom",
                    fontsize=6, color="black" if strong else "#999999", fontweight="bold" if strong else "normal")
ax.text(0.05, ypos(tree.root) + 0.6, f"//  root branch shortened\n(ingroup–NFAT distance {root_len:.2f})", fontsize=7, color="#555555", ha="left", va="bottom")
ax.set_xlim(-maxx * 0.02, maxx * 1.27)
ax.set_yticks([]); ax.set_ylabel("")
ax.set_xlabel("Substitutions per site")
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
leg1 = [Patch(color=v[1], label=v[0]) for v in dict((v[0], v) for v in LIN.values()).values()]
leg2 = [Patch(color=cls_col(k)[0], label=cls_col(k)[1]) for k in ("class I", "class II", "unclear", "outgroup")]
l1 = ax.legend(handles=leg1, title="Lineage (label colour)", loc="upper left", fontsize=8, title_fontsize=8, frameon=False)
ax.add_artist(l1)
ax.legend(handles=leg2, title="Class strip (domain architecture)", loc="upper left", bbox_to_anchor=(0.0, 0.78), fontsize=8, title_fontsize=8, frameon=False)
ax.set_title(title + "\nBranch labels: SH-aLRT / UFBoot (1000 replicates each); bold = well supported "
             "(SH-aLRT ≥ 80 and UFBoot ≥ 95). Rooted on human NFATC1–4.", fontsize=10)
plt.tight_layout()
plt.savefig(out + ".png", dpi=300); plt.savefig(out + ".svg")
print("saved", out + ".png")
