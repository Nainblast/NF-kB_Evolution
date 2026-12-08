# NF-κB/Rel Evolution Across Animals

A computational analysis of how the NF-κB/Rel transcription factor family is distributed
across eleven animal genomes, from mammals to sponges, how vertebrate and invertebrate
members are related, and which regions of the Rel homology domain (RHD) are most conserved.
Sequences come from UniProt and NCBI RefSeq; homology is checked with BLASTP, domains are
annotated with InterPro, and a maximum-likelihood RHD tree (MAFFT, trimAl, IQ-TREE) is
rooted on human NFAT proteins.

> This is a sequence-based analysis. It infers evolutionary relationships and conservation;
> it does not test protein function, DNA binding or signalling activity.

## Research question
How are NF-κB/Rel proteins distributed across selected animal lineages, how are vertebrate
and invertebrate members related, and which regions of the protein are most conserved?

### Objectives
1. Build a curated, documented set of NF-κB/Rel proteins from one genome per major lineage.
2. Confirm homology (BLASTP with a reciprocal best-hit check) and record absences.
3. Annotate domain architecture and assign each protein to class I (ankyrin repeats) or
   class II (no ankyrin repeats).
4. Infer a rooted maximum-likelihood phylogeny of the RHD with branch support.
5. Measure conservation along the RHD and relate it to the DNA-binding and dimerisation
   subdomains.

### Predictions recorded before the analysis
1. *C. elegans* has no NF-κB/Rel homolog.
2. *Drosophila* has one class I (Relish) and two class II proteins (Dorsal, Dif).
3. Each vertebrate has five genes (zebrafish possibly more).
4. Class I and class II proteins form separate clades.

## Species and sequences
| Code | Species | Lineage | Genes in dataset |
|---|---|---|---|
| Hsap | *Homo sapiens* | Mammal | NFKB1, NFKB2, RELA, RELB, REL |
| Mmus | *Mus musculus* | Mammal | 5 |
| Ggal | *Gallus gallus* | Bird | 5 |
| Xtro | *Xenopus tropicalis* | Amphibian | 5 |
| Drer | *Danio rerio* | Teleost fish | 5 |
| Bflo | *Branchiostoma floridae* | Amphioxus | 2 (one class I-like, one class II-like) |
| Spur | *Strongylocentrotus purpuratus* | Sea urchin | 2 (one class I-like, one class II-like) |
| Dmel | *Drosophila melanogaster* | Insect | 3 (Relish, Dorsal, Dif) |
| Cele | *Caenorhabditis elegans* | Nematode | none detected |
| Nvec | *Nematostella vectensis* | Sea anemone | 1 |
| Aque | *Amphimedon queenslandica* | Sponge | 1 |
| Out | *Homo sapiens* NFATC1–4 | Outgroup | 4 |

38 sequences in total (34 ingroup, 4 outgroup), all downloaded on 2026-12-08. Every
accession (with version), source database, isoform, length and download date is in
[`data/metadata.csv`](data/metadata.csv). Predicted (XP_) RefSeq models are flagged there.

## Workflow
Each step's settings, versions, commands and decisions are logged with dates in
[`workflow/analysis_notes.md`](workflow/analysis_notes.md).

| Step | What | Tool (version in the notes) | Output |
|---|---|---|---|
| 1 | Species set and inclusion rules | — | `workflow/analysis_notes.md` |
| 2 | Retrieve sequences, relabel, verify by SHA-256 | UniProt REST, NCBI E-utilities, Biopython | `data/raw/`, `data/processed/nfkb_all.fasta` |
| 3 | Homology check, reciprocal best hits | BLASTP (refseq_protein) | `blast/` |
| 4 | Domain architecture, RHD extraction | InterProScan (Pfam, SMART, PROSITE) | `domains/` |
| 5 | Align and trim the RHD | MAFFT L-INS-i, trimAl `-automated1` | `alignment/` |
| 6 | Maximum-likelihood tree | IQ-TREE (ModelFinder, UFBoot 1000, SH-aLRT 1000) | `phylogeny/` |
| 7 | Conservation | Python (identity matrix, Shannon entropy), ConSurf | `conservation/` |
| 8 | Figures | matplotlib/seaborn (Python) | `figures/` |

To rebuild the processed FASTA from the raw downloads:
```bash
python scripts/build_processed_fasta.py
```

## Status
- [x] Step 0: project setup
- [x] Step 1: species set and inclusion rules defined
- [x] Step 2: retrieve and organise sequences (BLAST results pending)
- [x] Step 3: confirm homology (RHD forward search + reciprocal check; NCBI BLAST jobs stuck in queue, see notes)
- [x] Step 4: domain architecture (InterPro 111.0)
- [x] Step 5: RHD alignment (MAFFT L-INS-i, trimAl)
- [x] Step 6: ML phylogeny (IQ-TREE 2, SH-aLRT/UFBoot) rooted on NFAT
- [x] Step 7: conservation and structure mapping
- [x] Step 8: robustness check (untrimmed alignment)
- [x] Report: full draft in [`report/report_draft.md`](report/report_draft.md) (~2,700 words; UniProt release number still to add)

## Main findings
- **Distribution:** NF-κB/Rel proteins were found in all sampled lineages except
  *C. elegans*, where no protein with any Rel-homology signature was detected. Each vertebrate,
  including zebrafish, has exactly five genes.
- **Vertebrate paralogs:** NFKB1, NFKB2, RELA, RELB and REL each form a well-supported clade
  (SH-aLRT/UFBoot ≥ 90/97), and RELA+REL are sisters (97.8/99).
- **Classes:** a class II clade (95.6/89) holds vertebrate RELA/RELB/REL plus amphioxus Rel,
  sea urchin Rel and *Drosophila* Dorsal/Dif. Invertebrate class I-like proteins sit on the
  class I side but with weak support.
- **Unresolved:** sponge and *Nematostella* NF-κB and *Drosophila* Relish have weakly supported
  positions that change without trimming (28 of 36 splits shared). Relish's placement with
  class II is likely long-branch attraction.
- **Conservation:** DNA-contacting and dimer-interface residues are more conserved than the
  rest of the RHD (mean fraction identical 0.74 and 0.76 vs 0.58; p = 0.00062 and 0.0034).
  The most conserved motifs include the DNA-recognition loop RFRYKCEGR (RELA 33–41).

## Figures and report
- Report draft: [`report/report_draft.md`](report/report_draft.md)
- Literature used, with PubMed IDs: [`report/literature.tsv`](report/literature.tsv)
- Figures in `figures/`: Fig. 1 domain architecture, Fig. 2 RHD tree, Fig. 3 identity heatmap,
  Fig. 4 conservation profile, Fig. S1 untrimmed-alignment tree. A PyMOL script for the structure
  view is in `conservation/color_1VKX_by_conservation.pml`.

## Limitations
- One genome per lineage, and several sequences are predicted gene models.
- "Not detected" means not found under the recorded search settings, not proof of absence.
- An RHD-only alignment (~300 positions) limits resolution of the deepest branches.
- Sequence analysis alone does not show DNA binding, dimerisation or function.

## Repository layout
| Folder | Contents |
|---|---|
| `data/raw/` | Original FASTA downloads, never edited |
| `data/processed/` | Relabelled and RHD-extracted sequences |
| `data/metadata.csv` | One row per sequence: label, species, accession, source, isoform, notes |
| `blast/` | BLASTP homology and reciprocal-best-hit checks |
| `domains/` | InterPro/InterProScan output and domain tables |
| `alignment/` | MAFFT alignments and trimAl-trimmed alignments |
| `phylogeny/` | IQ-TREE runs, tree files and logs |
| `conservation/` | ConSurf and per-residue conservation results |
| `figures/` | Domain architecture, RHD tree, identity heatmap, conservation profile |
| `scripts/` | Python/Biopython helper scripts |
| `report/` | Written report and literature list |
| `workflow/analysis_notes.md` | Dated log of every step, setting, tool version and decision |

## Key references
- Gilmore TD, Wolenski FS (2012). NF-κB: where did it come from and why? *Immunol Rev* 246:14–35.
- Williams LM, Gilmore TD (2020). Looking down on NF-κB. *Mol Cell Biol* 40:e00104-20.
- Glass BH et al. (2026). NF-κB: a diverse and multifunctional transcription factor in holozoans. *Mol Biol Evol* 43:msag059.
- Tools: MAFFT (Katoh & Standley 2013), trimAl (Capella-Gutiérrez et al. 2009), IQ-TREE 2
  (Minh et al. 2020), InterPro (Blum et al. 2025).

The full reference list is in the report.
