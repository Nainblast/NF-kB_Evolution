"""Step 4b: cut the Rel homology domain (RHD) out of each full-length protein.

RHD = start of Pfam RHD_DNA_bind (PF00554) to end of Pfam RHD_dimer (PF16179),
from domains/domain_summary.tsv, plus a 10-residue margin on each side (as in the guide).
Usage: python scripts/extract_rhd.py   (run from the project root)
"""
import csv
from Bio import SeqIO

MARGIN = 10
seqs = SeqIO.to_dict(SeqIO.parse("data/processed/nfkb_all.fasta", "fasta"))
out, coords = [], []
with open("domains/domain_summary.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        rec = seqs[row["Label"]]
        s = max(int(row["RHD_start"]) - MARGIN, 1)
        e = min(int(row["RHD_end"]) + MARGIN, len(rec))
        sub = rec[s - 1:e]
        sub.id, sub.name, sub.description = row["Label"], row["Label"], f"RHD {s}-{e}"
        out.append(sub)
        coords.append((row["Label"], s, e, e - s + 1))
SeqIO.write(out, "data/processed/rhd_with_outgroup.fasta", "fasta")
with open("domains/rhd_coordinates.csv", "w") as f:
    f.write("label,start,end,length\n")
    for c in coords:
        f.write(",".join(map(str, c)) + "\n")
print(f"wrote {len(out)} RHD sequences")
