# Analysis notes

A dated log of every step, setting, tool version and decision. Newest entries at the bottom.
Record anything you would need to reproduce or defend a result.

---

## 2026-12-08 — Step 0 (setup) and Step 1 (species set)

### Step 0: setup
- Created the project folder structure (see README.md).
- Created `data/metadata.csv` with one skeleton row per expected gene.
- No tools or databases run yet, so no versions to record.

### Step 1: species set

**Selection rule:** one well-annotated genome per major animal lineage, spread from
mammals to sponges, so that each branch of the tree tests something specific rather
than adding redundant sequences. 11 ingroup species plus an outgroup.

| Code | Species | Lineage | Why it is included | Expected NF-κB/Rel genes |
|---|---|---|---|---|
| Hsap | *Homo sapiens* | Mammal | Best-annotated reference; all five genes; source of BLAST queries | NFKB1, NFKB2, RELA, RELB, REL |
| Mmus | *Mus musculus* | Mammal | Second well-annotated mammal; checks the human set is typical | 5 |
| Ggal | *Gallus gallus* | Bird | Non-mammalian amniote | 5 |
| Xtro | *Xenopus tropicalis* | Amphibian | Diploid frog (X. laevis is allotetraploid and has extra gene copies) | 5 |
| Drer | *Danio rerio* | Teleost fish | Teleosts had an extra genome duplication, so extra copies are possible | 5, possibly more |
| Bflo | *Branchiostoma floridae* | Invertebrate chordate (amphioxus) | Branches before the vertebrate gene expansion | Expected one class I and one class II (to confirm) |
| Spur | *Strongylocentrotus purpuratus* | Echinoderm | Deuterostome invertebrate | To confirm by search |
| Dmel | *Drosophila melanogaster* | Insect | Well-studied invertebrate NF-κB system | Relish (class I), Dorsal and Dif (class II) |
| Cele | *Caenorhabditis elegans* | Nematode | Test for gene loss | Expected none |
| Nvec | *Nematostella vectensis* | Cnidarian | Early-branching animal | Expected at least one (to confirm) |
| Aque | *Amphimedon queenslandica* | Sponge | One of the earliest-branching animal lineages | Expected at least one (to confirm) |
| Outgroup | Human NFATC1, NFATC2, NFATC3, NFATC4 (RHD region) | — | Rel-homology-like DNA-binding region; related to but clearly outside NF-κB/Rel, so it roots the tree | — |

Not included: NFAT5 (could be added to the outgroup later); X. laevis (extra copies);
unicellular relatives of animals (possible later extension, guide says homologs are reported there).

### Inclusion rules (apply to every sequence)
1. **Source:** prefer reviewed UniProt (Swiss-Prot) or NCBI RefSeq records. If an
   unreviewed (TrEMBL) or predicted (XP_) sequence is used, record it in `Source_db` and `Notes`.
2. **One isoform per gene:** the canonical isoform in UniProt, or the longest isoform in NCBI.
   Record which in the `Isoform` column.
3. **No fragments** unless they are marked in `Notes` and the reason is justified here.
4. **Record absences.** A gene not found gets a row anyway, with `Notes` saying
   "not detected" plus the search settings. "Not found by my search" is a result, not proof
   the gene is missing.
5. Fill in accession with version, length and download date for every row from the live record.

### Testable predictions (hypotheses to check, not results)
1. *C. elegans* has no NF-κB/Rel homolog (gene loss in the nematode lineage).
2. *Drosophila* has one class I protein (Relish, with ankyrin repeats) and two class II
   proteins (Dorsal and Dif, without ankyrin repeats).
3. Each vertebrate has five NF-κB/Rel genes (zebrafish may have more after the teleost
   duplication).
4. In the RHD tree, class I (NFKB1/NFKB2/Relish-like) and class II (RELA/RELB/REL/Dorsal/Dif-like)
   proteins form separate clades.

### Next step
Step 2: retrieve sequences, starting with the five human UniProt entries, and fill in
`data/metadata.csv`.

---

## 2026-12-08 — Step 2: retrieve and organise the sequences

### Sources and versions
- UniProtKB via the REST API (rest.uniprot.org), queried 2026-12-08.
- NCBI Protein and Gene via E-utilities (eutils.ncbi.nlm.nih.gov), queried 2026-12-08.
- NCBI BLAST URL API (blastp, refseq_protein), submitted 2026-12-08.
- Every sequence was checked after saving: its length and SHA-256 hash were compared
  against the live database copy. All 42 downloaded records matched.

### How each group was found
1. **Human and NFAT outgroup:** fetched by accession from UniProt. All are reviewed
   (Swiss-Prot), *Homo sapiens*, canonical isoform. The outgroup is NFATC1 O95644,
   NFATC2 Q13469, NFATC3 Q12968, NFATC4 Q14934.
2. **Mouse, chicken, fly:** UniProt search for proteins with the RHD DNA-binding domain
   (InterPro IPR011539) in each organism. All 5 mouse, all 5 chicken and all 3 fly genes
   have Swiss-Prot entries, so those were used (canonical isoform).
3. **Frog and zebrafish:** no Swiss-Prot entries exist, so RefSeq was used. The rule was
   the curated NP_ record where one exists, otherwise the longest predicted XP_ isoform.
   - Frog RELA: the curated NP_001001211.1 (533 aa) was chosen over a predicted XP_ that
     is 1 aa longer. This is a deliberate exception to "longest", recorded in metadata.
   - Zebrafish: NCBI Gene has exactly one gene each for nfkb1, nfkb2, rela, relb and rel.
     A second nfkb2 Gene ID (100329567) is a retired record merged into 415100. So no
     extra teleost copies were found. This is relevant to prediction 3.
4. **Amphioxus, sea urchin, sea anemone, sponge, C. elegans:** the same UniProt RHD
   (IPR011539) search, then the matching RefSeq records were checked in NCBI.
   - Amphioxus: one NFKB1-like (p105-like) and one RELA-like (p65-like) model.
   - Sea urchin: NFkB (NP_999819.1, class I-like) and a p65-like model (class II-like).
     A 246 aa "partial, low quality" model (XP_030838637.1) was excluded as a fragment.
   - *Nematostella*: one NF-κB gene. RefSeq XP_048580669.1 (440 aa) was used. It matches
     the UniProt entries A7STR4, A7UNT2 and E5G601, which are Ser/Cys variants of the same
     protein. It is short (RHD plus a short tail), which is expected for this species.
   - Sponge: one NF-κB (NP_001266238.1, 1095 aa).
   - *C. elegans*: **0 proteins with an RHD domain in UniProt.** Recorded as "not detected".
5. **BLASTP:** human RELA (Q04206) and NFKB1 (P19838) were submitted against refseq_protein,
   restricted to each of these 5 organisms (10 searches). The jobs were still queued at
   NCBI when this entry was written. The job IDs are in `blast/blast_jobs_2026-12-08.tsv`.
   The results are collected and judged (E-value cut-off, reciprocal check) in Step 3.

### Files written
- `data/raw/uniprot_2026-12-08.fasta`: 26 UniProt records, unchanged (includes 3 extra
  *Nematostella* UniProt entries and A7S787, an RHD protein kept only for reference).
- `data/raw/ncbi_refseq_2026-12-08.fasta`: 16 RefSeq records, unchanged.
- `data/processed/nfkb_all.fasta`: 38 sequences with short labels (34 ingroup, 4 outgroup).
- `data/processed/label_to_accession.tsv`: the label-to-accession map used to build it.
- `scripts/build_processed_fasta.py`: rebuilds nfkb_all.fasta from the raw files and the map.
- `data/metadata.csv`: every column filled in. C. elegans is a row with no accession.

### Checks
- No fragments in the processed set. The shortest is *Nematostella* at 440 aa, which is
  still longer than an RHD (~300 aa).
- One isoform per gene, and every FASTA label matches a metadata row.
- Predicted (XP_) sequences are flagged in Source_db: Xtro NFKB1 and RELB, Drer NFKB1 and
  RELB, both amphioxus genes, sea urchin Rel, and *Nematostella*.

### Observations so far (confirm in Steps 3–4)
- Vertebrates: 5 genes in each of the 5 species, including zebrafish (prediction 3 holds so far).
- Fly: Relish plus Dorsal and Dif present (prediction 2 holds so far).
- *C. elegans*: no RHD protein detected (prediction 1 holds so far, pending BLAST).
- Amphioxus and sea urchin each have one class I-like and one class II-like gene. The
  *Nematostella* and sponge genes are named NF-κB (class I-like). Their domain architecture
  will be checked in Step 4.

---

## 2026-12-08 — Report (Steps 10–11, in progress)

- Literature searched in PubMed (E-utilities, PubMed build 2026.12.07) on 2026-12-08 using the
  guide's suggested phrases plus paper titles. 39 references verified by PMID and DOI; list in
  `report/literature.tsv`. Abstracts were read for every paper whose content is cited in the text.
- `report/report_draft.md`: introduction and methods written (~2,200 words without placeholders);
  results, discussion, conclusion and abstract are `[RESULT]`/`[TODO]` placeholders to fill from
  Steps 3–8. Versions still to add: UniProt release, BLAST, InterPro, MAFFT, trimAl, IQ-TREE, Python/Biopython.
- README.md rewritten to the guide's Step 12 checklist (summary, objectives, species, workflow, limitations, references).

---

## 2026-12-08 — Environment for Steps 3–8

The cloud machine used for this analysis could not reach UniProt, NCBI, EBI or RCSB
directly. Those queries were made through a web browser on the same day, and every
sequence and alignment that came back was checked with a SHA-256 hash. Local tools were
installed with pip (Python 3.13):

| Tool | Version | Role |
|---|---|---|
| Biopython | 1.88 | FASTA handling, pairwise alignment, tree I/O |
| pytrimal | 0.8.5 | trimAl bindings (`-automated1`) |
| piqtree | 0.8.4 | IQ-TREE 2 bindings (ModelFinder, ML tree, UFBoot, SH-aLRT) |
| matplotlib / seaborn / pandas / scipy | 3.11.2 / 0.13.2 / 3.0.5 / 1.18.1 | figures and statistics |
| MAFFT | v7.511 (official server, mafft.cbrc.jp) | L-INS-i alignment |
| UniProtKB | release 2026_04 (4 Nov 2026; from the REST x-uniprot-release header) | sequence source |
| InterPro | release 111.0 (Pfam 39.0, SMART 9.0, PROSITE 2026_01, CDD 3.21) | domain annotation |

Standalone conda or binary installs of mafft/trimal/iqtree2 were not possible on this machine.
On your own computer you can run the command-line equivalents shown in each script.

## 2026-12-08 — Step 3: confirm homology

- **NCBI BLASTP (refseq_protein, organism-restricted, human RELA and NFKB1 queries):**
  10 jobs were submitted (RIDs in `blast/blast_jobs_2026-12-08.tsv`), plus one test job. All
  were still in NCBI's "WAITING" queue after more than 2 hours, so no BLAST tables were
  produced. Re-run them yourself on the BLAST website with the settings in that file.
- **Forward search, used instead:** a UniProtKB query for any Rel-homology signature (Pfam PF00554
  or PF16179, PROSITE PS50254, InterPro IPR011539, IPR037059 or IPR032397) was run in each
  invertebrate proteome. Results are in `blast/forward_search_rhd_signatures_2026-12-08.tsv`.
  - **C. elegans: 0 proteins with any RHD signature** (not even an NFAT). Recorded as not
    detected. This supports prediction 1 under these settings.
  - Other species: every NF-κB/Rel entry found is already in the dataset. The extra RHD
    proteins in *Nematostella* (A7S787) and sponge (A0A1X7V2G8) are NFAT-family proteins
    (PANTHER PTHR12533) and were excluded.
- **Reciprocal check (`scripts/reciprocal_check.py`):** each of the 29 non-human proteins was
  aligned locally (Smith–Waterman, BLOSUM62, gap open 11, extend 1) against the 9 human RHD
  proteins (5 NF-κB/Rel and NFATC1–4). **All 29 have an NF-κB/Rel protein as their best human
  hit, never an NFAT, so all pass.** Table: `blast/reciprocal_check_vs_human_RHD_set.tsv`.
  - Vertebrate orthologs hit their own human gene (for example Drer_RELB → RELB).
  - Invertebrate class I-like proteins (Bflo_NFkB, Spur_NFkB, Dmel_Relish, Nvec_NFkB, Aque_NFkB)
    hit NFKB1. Class II-like proteins (Bflo_Rel, Spur_Rel, Dorsal, Dif) hit REL.
  - Weakest hit: Dmel_Relish to NFKB1 at 30.6% identity over 770 aa.
  - Limitation: this checks against the 9 human RHD proteins, not the whole human proteome.

## 2026-12-08 — Step 4: domain architecture

- **Source:** InterPro precomputed InterProScan matches (release 111.0) were retrieved by
  sequence MD5 from the InterPro match-lookup API (POST https://www.ebi.ac.uk/interpro/matches/api/matches).
  This gives the same matches InterProScan would report for these exact sequences, and all
  38 were found. Pfam 39.0 domain coordinates are in `domains/domain_coordinates_pfam39.tsv`,
  and the per-protein summary with class assignment is in `domains/domain_summary.tsv`.
- **Class rule:** an RHD followed by ankyrin repeats is class I. An RHD with no ankyrin repeats
  is class II. "-like" marks invertebrate proteins.
- **Results:**
  - All vertebrate NFKB1/NFKB2: RHD + ankyrin repeats + death domain.
  - RELA, RELB, REL: RHD only, plus the RelB leucine zipper and transactivation domains in mammals.
  - Amphioxus, sea urchin and sponge NF-κB: RHD + ankyrin repeats + death domain (class I-like).
  - Relish: RHD + ankyrin repeats but no death domain.
  - Dorsal, Dif, Bflo_Rel and Spur_Rel: RHD only (class II-like).
  - *Nematostella* NF-κB: RHD only, with no ankyrin repeats or death domain. Its class is
    unclear by architecture, although it is NFKB1-like by sequence.
- **Figure 1:** `figures/fig1_domain_architecture.png` (`scripts/plot_domains.py`).

## 2026-12-08 — Step 5: RHD alignment

- **RHD extraction:** from the Pfam RHD_DNA_bind start to the RHD_dimer end, ±10 residues
  (`scripts/extract_rhd.py` → `data/processed/rhd_with_outgroup.fasta`, `domains/rhd_coordinates.csv`).
  RHD lengths are 287–351 aa.
- **MAFFT v7.511 L-INS-i** on the official server (BLOSUM62, gap opening 1.53, input order).
  Command-line equivalent: `mafft --localpair --maxiterate 1000`. Output:
  `alignment/rhd_aligned_mafft_linsi.fasta`, **402 columns**, 38 sequences. The ungapped
  sequences matched the input exactly, and the file's hash matched the server copy.
- **Check:** the DNA-recognition loop motif R-F-R-Y-x-C-E-G (R-A-H-Y-E-T-E-G in NFAT) falls in
  the same columns in all 38 sequences. No sequence is mostly gaps (maximum gap fraction 0.29, in NFATC3/4).
- **trimAl -automated1** (pytrimal 0.8.5): **402 → 231 columns** → `alignment/rhd_trimmed.fasta`
  (`scripts/trim_alignment.py`).

## 2026-12-08 — Step 6: maximum-likelihood phylogeny (IQ-TREE 2)

- **Tool:** IQ-TREE 2 run through its Python bindings, piqtree 0.8.4 (pip). The standalone
  IQ-TREE binary could not be installed in this environment. Script: `scripts/run_iqtree.py`.
- **Command run:**
  `python3 -I scripts/run_iqtree.py alignment/rhd_trimmed.fasta phylogeny/rhd_tree`
  This is equivalent on the command line to:
  `iqtree2 -s alignment/rhd_trimmed.fasta -m MFP -B 1000 -alrt 1000 -seed 1 -T 1 --prefix phylogeny/rhd_tree`
- **ModelFinder** (protein models, +I/+G4/+F combinations) → `phylogeny/rhd_tree.modelfinder.json`.
  - Best model by BIC: **Q.insect+G4**. This model was used for the tree.
  - Best model by AIC/AICc: Q.insect+I+G4.
- **Tree:** log-likelihood −8037.97. Supports are **SH-aLRT / UFBoot (1000 replicates each)**.
  - Raw output: `phylogeny/rhd_tree.treefile` (unrooted, labels SH/UF).
  - Rooted tree: `phylogeny/rhd_tree.rooted.nwk`, rooted on human NFATC1–4.
  - Figure: `figures/fig2_rhd_tree.png` (`scripts/plot_tree.py`).
  - In Fig. 2 the very long ingroup–NFAT branch (3.66 subst/site) is drawn shortened.
  - Supports are re-attached by bipartition after rooting, because Biopython's re-rooting does not move node labels.
- **Key nodes (SH-aLRT/UFBoot):**
  - Vertebrate paralog clades, all well supported:
    - NFKB1 95.6/99 and NFKB2 99.6/100; NFKB1+NFKB2 93.2/93.
    - RELA 94.1/99 and REL 90.3/97; RELA+REL 97.8/99.
    - RELB 99.3/100.
  - "Rel" (class II-type) clade: 95.6/89. It holds the vertebrate RELA/REL/RELB plus Bflo_Rel,
    Spur_Rel and Dorsal+Dif (Dorsal+Dif 99.2/100).
  - With Relish added: 90.7/76. With *Nematostella* NF-κB added: 78.7/34 (weak).
  - Class I clade (vertebrate NFKB1/2): Spur_NFkB joins at 50/67 (weak). Bflo_NFkB and Aque_NFkB
    are successive outer branches (84.1/33 and 53.1/61, weak).
  - Invertebrate placements:
    - Bflo_Rel is sister to vertebrate RELB (88.5/75).
    - Spur_Rel is sister to RELA+REL (62.1/56).
    - The relationships among the RELB group, the RELA/REL group and Dorsal/Dif are unresolved (0/18).
  - Interpretation:
    - The split between the vertebrate class I paralogs and the vertebrate class II paralogs is well supported.
    - The invertebrate class I-like proteins (sea urchin, amphioxus and sponge NF-κB) sit on the class I side of the tree, but with weak support.
    - Relish groups with the Rel side (90.7/76), even though its architecture is class I. Relish is the longest branch in the tree (1.40 subst/site), so long-branch attraction is a likely cause and this grouping should not be over-read.

## 2026-12-08 — Step 7: conservation and structure mapping

- **Script:** `python3 -I scripts/conservation.py`.
- **Identity matrix:** pairwise % identity on the trimmed alignment, ignoring gap positions →
  `conservation/rhd_identity_matrix.csv` and `figures/fig3_rhd_identity_heatmap.png` (ordered by the ML tree).
- **Per-column conservation:**
  - Computed for the 34 ingroup sequences on the untrimmed MAFFT alignment, numbered by mouse RELA (Q04207).
  - Measures: fraction of sequences sharing the most common residue, and Shannon entropy.
  - Output: `conservation/rhd_conservation_profile.csv` and `figures/fig4_rhd_conservation_profile.png`.
  - Numbering checked: RELA 33–41 = RFRYKCEGR.
- **Interface residues:**
  - Source: PDBe interface API for Q04207, i.e. residues in contact in deposited structures → `conservation/interface_residues_mouse_RELA_Q04207.tsv`.
  - 33 DNA-contacting and 18 dimer-interface residues.
- **Results:** `conservation/conservation_summary.txt`.
  - **DNA-contacting residues:** mean fraction identical 0.74, against 0.58 for the other RHD residues.
    Mean entropy 0.89 bits against 1.66. One-sided Mann-Whitney p = 0.00062.
  - **Dimer-interface residues:** 0.76 against 0.58. One-sided Mann-Whitney p = 0.0034.
  - 72 of 291 RHD columns are ≥90% identical across the 34 NF-κB/Rel proteins.
  - **Most conserved 9-residue windows** (RELA numbering):
    - 33–41 RFRYKCEGR: the DNA-recognition loop, 0.87.
    - 216–224 CDKVQKEDI: 0.92.
    - 243–251 DVHRQVAIV: 0.88, dimer interface.
    - 85–93 PHPHELVGK: 0.81.
    - 153–161 DLNAVRLCF: 0.79.
    - 113–121 FQNLGIQCV: 0.77.
- **Structure mapping:**
  - Script: `conservation/color_1VKX_by_conservation.pml`.
  - Structure: PDB 1VKX, the mouse p50/p65 heterodimer on DNA.
  - Mouse p65 (chain A) is coloured by fraction identical, from white (≤0.3, variable) to blue (1.0, conserved). Residues outside the alignment are yellow, p50 is grey and DNA is orange.
  - To use it, open PyMOL and run `@conservation/color_1VKX_by_conservation.pml`.
  - The script was generated but not rendered here (no PyMOL in this environment).

## 2026-12-08 — Step 8: robustness check (untrimmed alignment)

- **Command:** `python3 -I scripts/run_iqtree.py alignment/rhd_aligned_mafft_linsi.fasta phylogeny/rhd_tree_untrimmed`
  (402 columns, no trimming; same settings, seed 1).
- **ModelFinder BIC best:** Q.insect+I+G4. Log-likelihood −14028.78.
- **Figure:** `figures/figS1_rhd_tree_untrimmed.png`.
- **Comparison:** 28 of 36 splits are shared with the main tree.
- **Stable splits, recovered with similar or higher support:**
  - All five vertebrate paralog clades: NFKB1 99.5/100, NFKB2 99.7/96, RELA 97.6/99, REL 96.6/100, RELB 98.4/100.
  - RELA+REL 100/100; NFKB1+NFKB2 94.9/88.
  - The Rel clade with Bflo_Rel, Spur_Rel and Dorsal/Dif: 94.3/95.
  - Dorsal+Dif 99.2/100.
  - The Spur_NFkB + vertebrate class I clade: 89.3/59.
  - Relish again groups with the Rel side (30/58, weak).
- **Unstable placements:**
  - *Nematostella* NF-κB becomes the earliest-branching ingroup lineage (32.6/26). In the main tree it was sister to the Rel side (78.7/34).
  - Sponge NF-κB moves to the Rel side (25.9/32). In the main tree it was the earliest-branching ingroup lineage (53.1/61).
  - Spur_Rel moves outside the vertebrate/amphioxus/insect Rel group (82.8/84). In the main tree it was sister to RELA+REL (62.1/56).
  - Bflo_NFkB groups with Spur_NFkB + vertebrate class I (62.5/45).
- **Conclusion:** the vertebrate paralog relationships and the class I and class II groupings of
  the bilaterian proteins do not depend on trimming. The positions of the earliest-branching
  lineages (sponge, cnidarian) and of the long-branch invertebrate sequences (Relish, Spur_Rel) are
  not resolved by RHD sequence alone.

## Outstanding / not done
- **NCBI BLASTP URL-API jobs:** they stayed in the queue (WAITING) for over 2 hours on 2026-12-08.
  Homology rests on the UniProt RHD-signature forward search plus the local reciprocal check
  (Step 3). Re-run the RIDs in `blast/blast_jobs_2026-12-08.tsv`, or run BLASTP on the web, to complete the table.
- **Structure figure (Fig. 5):** not rendered because PyMOL was not available. Run
  `conservation/color_1VKX_by_conservation.pml` in PyMOL; the last line in the script shows how to save the PNG.
- **ConSurf web server:** not used. Conservation was computed locally (Step 7) from the same alignment.
- 2026-12-08 19:19 IST: re-checked all 10 BLAST RIDs. All are still WAITING. One final check is scheduled for about 21:20 IST.

## 2026-12-08 — Report filled in

- `report/report_draft.md` now complete: abstract, results, discussion and conclusion written from
  `workflow/results_summary_for_report.md`; methods updated to what was actually run (no BLAST table,
  InterPro 111.0 lookup, MAFFT server, pytrimal, piqtree, Python figures, no ConSurf/iTOL).
  Main text (introduction to conclusion) ~2,700 words; abstract ~190.
- Only open item in the report: UniProt release number (Section 2.1).
- README "Main findings" filled in.
- 2026-12-08 21:20 IST: final BLAST check. All 10 RIDs are still WAITING after about 5 h, so I stopped checking. To get the E-value table, re-run BLASTP on the NCBI web page (see Outstanding).
