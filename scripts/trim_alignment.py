"""Step 5b: trim the MAFFT alignment with trimAl's -automated1 heuristic.

Uses pytrimal (Python bindings of trimAl). Command-line equivalent:
    trimal -in alignment/rhd_aligned_mafft_linsi.fasta -out alignment/rhd_trimmed.fasta -automated1
"""
import pytrimal
from Bio import SeqIO

IN, OUT = "alignment/rhd_aligned_mafft_linsi.fasta", "alignment/rhd_trimmed.fasta"
recs = list(SeqIO.parse(IN, "fasta"))
aln = pytrimal.Alignment([r.id.encode() for r in recs], [str(r.seq) for r in recs])
trimmed = pytrimal.AutomaticTrimmer("automated1").trim(aln)
with open(OUT, "w") as f:
    for name, seq in zip(trimmed.names, trimmed.sequences):
        f.write(f">{name.decode()}\n{seq}\n")
print(f"pytrimal {pytrimal.__version__} (trimAl {pytrimal.__trimal_version__ if hasattr(pytrimal,'__trimal_version__') else 'bundled'})")
print(f"alignment length before: {len(recs[0].seq)}  after: {len(trimmed.sequences[0])}")
print(f"columns kept: {sum(trimmed.residues_mask)}")
