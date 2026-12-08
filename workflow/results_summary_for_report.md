# Results summary (2026-12-08): figures, key numbers and how they were produced

Full commands, versions and caveats are in `workflow/analysis_notes.md`.

## Methods
- **Homology:** no BLAST E-value table. The NCBI BLAST URL-API jobs stayed in WAITING for more than 2 h.
  - Homology rests on two checks:
    - a forward search of UniProt for RHD signatures;
    - a local reciprocal check against the human RHD set.
  - All 29 non-human sequences PASS: `blast/reciprocal_check_vs_human_RHD_set.tsv`.
- **Domains:** InterPro 111.0 precomputed matches (Pfam 39.0, SMART 9.0, PROSITE 2026_01, CDD 3.21).
- **Alignment:**
  - MAFFT v7.511 L-INS-i: 402 columns.
  - trimAl automated1 (pytrimal 0.8.5): 231 columns.
- **Tree:** IQ-TREE 2 via piqtree 0.8.4.
  - Model: ModelFinder BIC best Q.insect+G4. AIC/AICc best: Q.insect+I+G4.
  - Fit: log-likelihood −8037.97.
  - Support: SH-aLRT/UFBoot, 1000 replicates each; seed 1.
  - Rooting: on human NFATC1–4.
  - Command-line equivalent: `iqtree2 -s alignment/rhd_trimmed.fasta -m MFP -B 1000 -alrt 1000 -seed 1`.

## Key nodes (SH-aLRT/UFBoot)
- **Vertebrate paralog clades:**
  - NFKB1 95.6/99; NFKB2 99.6/100.
  - RELA 94.1/99; REL 90.3/97; RELB 99.3/100.
  - RELA+REL 97.8/99; NFKB1+NFKB2 93.2/93.
- **Class II (Rel) clade:**
  - Vertebrate Rels + Bflo_Rel + Spur_Rel + Dorsal/Dif: 95.6/89. Dorsal+Dif: 99.2/100.
  - Bflo_Rel is sister to RELB (88.5/75).
- **Class I side:**
  - Spur_NFkB joins vertebrate class I at 50/67.
  - Bflo_NFkB (84.1/33) and Aque_NFkB (53.1/61) are weakly supported successive outer branches.
- **Relish:** groups with the Rel side (90.7/76) despite its class I architecture. It is the longest branch (1.40 subst/site), so this is likely long-branch attraction.
- **Nvec_NFkB:** sister to the Rel side, weakly supported (78.7/34).

## Robustness check (untrimmed alignment, 402 columns)
- Model Q.insect+I+G4. 28 of 36 splits are shared with the main tree.
- **Stable:**
  - all paralog clades;
  - RELA+REL (100/100);
  - the class I clade (94.9/88);
  - the Rel clade (94.3/95);
  - Spur_NFkB + vertebrate class I (89.3/59).
- **Moved:**
  - Nvec becomes the earliest-branching lineage.
  - Aque moves to the Rel side.
  - Spur_Rel moves outside the main Rel group.
  - Bflo_NFkB groups with Spur_NFkB + class I.
- **Conclusion:** the deep placements of sponge, cnidarian and long-branch sequences are unresolved.

## Conservation (34 ingroup sequences, mouse RELA Q04207 numbering)
- **DNA-contact residues** (n=33, PDBe interfaces):
  - Mean fraction identical: 0.74, against 0.58 for the other residues.
  - Mean entropy: 0.89 bits, against 1.66.
  - One-sided Mann-Whitney p = 0.00062.
- **Dimer-interface residues** (n=18): 0.76 against 0.58; p = 0.0034.
- **Highly conserved columns:** 72 of 291 columns are ≥90% identical.
- **Most conserved 9-residue windows** (mean fraction identical in brackets):
  - 33–41 RFRYKCEGR, the DNA-recognition loop (0.87).
  - 216–224 CDKVQKEDI (0.92).
  - 243–251 DVHRQVAIV, dimer interface (0.88).
  - 85–93 PHPHELVGK (0.81).
  - 153–161 DLNAVRLCF (0.79).
  - 113–121 FQNLGIQCV (0.77).
- **Structure:** a PyMOL script colours PDB 1VKX chain A by conservation:
  `conservation/color_1VKX_by_conservation.pml`. It has not been rendered, because PyMOL was not available.

## Figures (each as .png and .svg)
- Fig. 1: `figures/fig1_domain_architecture.png`
- Fig. 2: `figures/fig2_rhd_tree.png`
- Fig. 3: `figures/fig3_rhd_identity_heatmap.png`
- Fig. 4: `figures/fig4_rhd_conservation_profile.png`
- Fig. S1: `figures/figS1_rhd_tree_untrimmed.png`
