"""Step 3 (local part): reciprocal best-hit check against the human RHD protein set.

Each non-human full-length protein is aligned (Smith-Waterman, BLOSUM62, gap open 11 /
extend 1 — the BLASTP defaults) against every human NF-kB/Rel protein (NFKB1, NFKB2, RELA,
RELB, REL) and the human NFAT outgroup (NFATC1-4). The best-scoring human protein is the
reciprocal hit. A candidate passes if its best human hit is an NF-kB/Rel protein, not an NFAT.
This is a targeted check: it cannot find hits outside these 9 human proteins.
"""
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

seqs = {r.id: str(r.seq) for r in SeqIO.parse("data/processed/nfkb_all.fasta", "fasta")}
human = {k: v for k, v in seqs.items() if k.startswith(("Hsap_", "Out_NFAT"))}
al = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                     open_gap_score=-11, extend_gap_score=-1)

def ident(a, b):
    aln = al.align(a, b)[0]
    m = n = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        seg1, seg2 = a[s1:e1], b[s2:e2]
        m += sum(x == y for x, y in zip(seg1, seg2)); n += len(seg1)
    return aln.score, 100 * m / n if n else 0, n

rows = []
for q, qs in seqs.items():
    if q.startswith(("Hsap_", "Out_")):
        continue
    hits = sorted(((ident(qs, hs), h) for h, hs in human.items()), reverse=True)
    (s1, p1, n1), h1 = hits[0]
    (s2, p2, n2), h2 = hits[1]
    best_nfat = max(((sc, h) for (sc, _, _), h in hits if h.startswith("Out_")))
    passed = not h1.startswith("Out_")
    rows.append([q, h1, f"{s1:.0f}", f"{p1:.1f}", n1, h2, f"{s2:.0f}", best_nfat[1], f"{best_nfat[0]:.0f}",
                 "PASS" if passed else "FAIL"])
hdr = ["Label", "Best_human_hit", "SW_score", "Identity_%", "Aligned_len", "Second_hit", "Second_score",
       "Best_NFAT", "Best_NFAT_score", "Reciprocal_check"]
with open("blast/reciprocal_check_vs_human_RHD_set.tsv", "w") as f:
    f.write("\t".join(hdr) + "\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
for r in rows:
    print("\t".join(map(str, r)))
