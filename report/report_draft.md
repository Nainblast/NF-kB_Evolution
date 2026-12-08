# Evolution of the NF-κB/Rel transcription factor family across animals: a Rel homology domain phylogeny and conservation analysis of eleven metazoan genomes

*Draft, 2026-12-08. All numbers come from this project's own runs (`workflow/analysis_notes.md`,
`workflow/results_summary_for_report.md`). Items still to do are listed at the end.*

---

## Abstract

NF-κB/Rel transcription factors share a Rel homology domain (RHD) and fall into class I
(NFKB1, NFKB2; with C-terminal ankyrin repeats) and class II (RELA, RELB, REL; without). I
asked how these proteins are distributed across animals, how vertebrate and invertebrate
members are related, and which RHD regions are most conserved. Thirty-four NF-κB/Rel proteins
from eleven species, from human to sponge, were analysed with four human NFAT proteins as
outgroup. Homology was checked by domain-signature searches and a reciprocal similarity test,
domains were annotated with InterPro 111.0, and a maximum-likelihood RHD tree (231 positions)
was inferred with IQ-TREE 2. No RHD protein was detected in *Caenorhabditis elegans*. Each
vertebrate had five genes, each forming a well-supported paralog clade (UFBoot 97–100%).
Amphioxus, sea urchin and *Drosophila* had both class I-like and class II-like proteins, and
their class II-like proteins grouped with vertebrate RELA/RELB/REL, consistent with the class
split predating bilaterians. Placements of the sponge, sea anemone and *Drosophila* Relish
proteins were weakly supported and changed without alignment trimming. DNA- and
dimer-contacting residues were more conserved than the rest of the RHD (fraction identical
0.74 and 0.76 versus 0.58).

---

## 1. Introduction

Nuclear factor-κB (NF-κB) is a family of dimeric transcription factors that controls genes
for inflammation, immunity, cell survival, proliferation and development (Oeckinghaus &
Ghosh, 2009; Hayden & Ghosh, 2012). In resting cells NF-κB dimers are held in the cytoplasm
by inhibitor of κB (IκB) proteins. Most activating signals converge on the IκB kinase
complex, which marks IκB for proteasomal degradation and frees NF-κB to enter the nucleus
and bind κB sites in DNA (Hayden & Ghosh, 2008; Oeckinghaus & Ghosh, 2009).

Mammals have five NF-κB/Rel genes: *NFKB1* (p105/p50), *NFKB2* (p100/p52), *RELA* (p65),
*RELB* and *REL* (c-Rel) (Gilmore, 2006). All share an N-terminal Rel homology domain (RHD)
of about 300 residues that mediates DNA binding, dimerisation, nuclear localisation and IκB
binding. Crystal structures showed that the RHD folds into two immunoglobulin-like
subdomains: an N-terminal one whose loops make most base-specific DNA contacts, and a
C-terminal one that forms the dimer interface from residues strongly conserved across the
family (Ghosh et al., 1995; Müller et al., 1995; Chen et al., 1998). Class I proteins (NFKB1,
NFKB2) carry C-terminal ankyrin repeats that act as a built-in IκB and are removed by
processing. Class II proteins (RELA, RELB, REL) carry transactivation regions instead
(Gilmore, 2006).

The RHD also occurs in the NFAT transcription factors. Genomic analysis suggests the Rel
domain was combined with different downstream sequences to give the NF-κB/Dorsal, NFAT and
TonEBP families (Graef et al., 2001). NFATs therefore align to NF-κB across the RHD but lie
clearly outside the family, which makes them a natural outgroup.

NF-κB is much older than vertebrates. *Drosophila* has a class I-like protein, Relish, and two
class II-like proteins, Dorsal and Dif, which act in the Imd and Toll immune pathways (Hetru &
Hoffmann, 2009). Amphioxus has one protein of each class, which form functional NF-κB/IκB
complexes (Yuan et al., 2013). Homologs have been described in the sea anemone *Nematostella
vectensis* (Sullivan et al., 2007) and the sponge *Amphimedon queenslandica* (Gauthier &
Degnan, 2008; Williams et al., 2020), and NF-κB-like proteins exist even in unicellular
relatives of animals (Williams et al., 2021; Williams & Gilmore, 2020; Glass et al., 2026).
In contrast, *Caenorhabditis elegans* has no Rel protein (Graef et al., 2001), although it
keeps some upstream Toll pathway components (Pujol et al., 2001).

Two features make the family a good case study. First, architecture varies: the sponge
protein resembles vertebrate p100/p105, with an RHD followed by ankyrin repeats (Gauthier &
Degnan, 2008), whereas the *Nematostella* protein lacks the repeats and is paired with
separate IκB-like genes (Sullivan et al., 2007). Second, the five vertebrate genes probably
arose by duplication, plausibly during the two rounds of whole-genome duplication early in
vertebrate evolution (Dehal & Boore, 2005; Putnam et al., 2008). Phylogenies have also been
used to ask whether NF-κB's immune roles in insects and vertebrates were inherited or
acquired independently (Friedman & Hughes, 2002; Gilmore & Wolenski, 2012).

This project asked: **how are NF-κB/Rel proteins distributed across selected animal
lineages, how are vertebrate and invertebrate members related, and which regions of the RHD
are most conserved?** Before the analysis I recorded four predictions: *C. elegans* has no
homolog; *Drosophila* has one class I and two class II proteins; each vertebrate has five
genes; and class I and class II proteins form separate clades.

---

## 2. Materials and methods

Every step, setting, version and date is logged in `workflow/analysis_notes.md`. All
queries were run on 2026-12-08. Database queries were made through a web browser, and every
sequence and alignment returned was checked against the server copy by SHA-256 hash.

### 2.1 Species and sequences

One well-annotated genome was chosen per major lineage (Table 1): two mammals, a bird,
*Xenopus tropicalis* (diploid, unlike *X. laevis*), zebrafish (to test for copies from the
teleost genome duplication), amphioxus (branching before the vertebrate expansion), sea
urchin, *Drosophila*, *C. elegans* (a test for gene loss), *Nematostella* and a sponge. Human
NFATC1–4 (O95644, Q13469, Q12968, Q14934) formed the outgroup.

**Table 1. Species and NF-κB/Rel proteins in the dataset.**

| Species | Lineage | Proteins | Source |
|---|---|---|---|
| *Homo sapiens* | mammal | NFKB1, NFKB2, RELA, RELB, REL | Swiss-Prot |
| *Mus musculus* | mammal | NFKB1, NFKB2, RELA, RELB, REL | Swiss-Prot |
| *Gallus gallus* | bird | NFKB1, NFKB2, RELA, RELB, REL | Swiss-Prot |
| *Xenopus tropicalis* | amphibian | NFKB1\*, NFKB2, RELA, RELB\*, REL | RefSeq |
| *Danio rerio* | teleost | NFKB1\*, NFKB2, RELA, RELB\*, REL | RefSeq |
| *Branchiostoma floridae* | amphioxus | NF-κB\*, Rel\* | RefSeq |
| *Strongylocentrotus purpuratus* | sea urchin | NF-κB, Rel\* | RefSeq |
| *Drosophila melanogaster* | insect | Relish, Dorsal, Dif | Swiss-Prot |
| *Caenorhabditis elegans* | nematode | none detected | — |
| *Nematostella vectensis* | sea anemone | NF-κB\* | RefSeq |
| *Amphimedon queenslandica* | sponge | NF-κB | RefSeq |
| *Homo sapiens* (outgroup) | — | NFATC1–4 | Swiss-Prot |

\* predicted (XP_) model. Accessions, lengths and isoforms are in `data/metadata.csv`.

Sequences came from UniProtKB (UniProt Consortium, 2025), release 2026_04 (4 November 2026), and NCBI
RefSeq. Rules: prefer Swiss-Prot or curated RefSeq (NP_) records and flag predicted (XP_)
ones; keep one isoform per gene (UniProt canonical, else the longest RefSeq isoform); exclude
fragments; record genes not found as "not detected" with the search used. Mouse, chicken and
fly proteins were found by UniProt searches for the RHD domain (InterPro IPR011539); frog
and zebrafish proteins from RefSeq, with NCBI Gene checked for extra zebrafish paralogs. Frog
RELA used the curated NP_001001211.1 rather than a predicted record one residue longer.
Sequences were relabelled with Biopython (Cock et al., 2009).

### 2.2 Homology

BLASTP searches (Altschul et al., 1997; Camacho et al., 2009) of human RELA and NFKB1 against
NCBI `refseq_protein` for each invertebrate were submitted but stayed in the NCBI queue for
over two hours without results. Homology was instead checked in two ways. A forward search
of UniProtKB in each invertebrate retrieved every protein with any Rel-homology signature
(Pfam PF00554 or PF16179, PROSITE PS50254, InterPro IPR011539, IPR037059 or IPR032397), and
NFAT-family proteins (PANTHER PTHR12533) were excluded. Then each of the 29 non-human
proteins was aligned locally (Smith–Waterman, BLOSUM62, gap open 11, extend 1) against the
nine human RHD proteins. It passed if its best match was an NF-κB/Rel protein rather than an
NFAT, following reciprocal best-hit logic (Moreno-Hagelsieb & Latimer, 2008).

### 2.3 Domain architecture

Precomputed InterProScan matches for all 38 sequences were retrieved by sequence MD5 from
InterPro 111.0 (Blum et al., 2025; Pfam 39.0, SMART 9.0, PROSITE 2026_01, CDD 3.21). The RHD
DNA-binding (PF00554) and dimerisation (PF16179) subdomains, ankyrin repeats and death
domains were recorded. Proteins with ankyrin repeats after the RHD were called class I and
those without class II ("-like" for invertebrates). Each RHD, from the start of PF00554 to
the end of PF16179 plus 10 residues on each side (287–351 residues), was extracted.

### 2.4 Alignment and phylogeny

RHDs were aligned with MAFFT v7.511 L-INS-i (`--localpair --maxiterate 1000`; Katoh &
Standley, 2013). Alignment quality was checked by confirming that the DNA-recognition motif
(R-F-R-Y-x-C-E-G in NF-κB, R-A-H-Y-E-T-E-G in NFAT) fell in the same columns in all
sequences and that no sequence was mostly gaps. Columns were trimmed with trimAl
`-automated1` (Capella-Gutiérrez et al., 2009) through pytrimal 0.8.5. No sequence was removed.

A maximum-likelihood tree was inferred with IQ-TREE 2 (Minh et al., 2020) through its
Python bindings piqtree 0.8.4, equivalent to `iqtree2 -s alignment/rhd_trimmed.fasta -m MFP
-B 1000 -alrt 1000 -seed 1`. ModelFinder chose the model by BIC (Kalyaanamoorthy et al.,
2017), and support came from 1,000 ultrafast bootstrap (Hoang et al., 2018) and 1,000
SH-aLRT replicates (Guindon et al., 2010). Branches with SH-aLRT ≥ 80 and UFBoot ≥ 95 were
called well supported. The tree was rooted on NFAT. As a robustness check, the tree was
rebuilt from the untrimmed alignment and shared splits were counted.

### 2.5 Conservation

Pairwise identity between all trimmed RHD sequences was computed ignoring gapped positions.
Per-column conservation for the 34 NF-κB/Rel proteins was measured on the untrimmed alignment
as the fraction sharing the most common residue and as Shannon entropy, numbered by mouse
RELA (Q04207). DNA-contacting (n = 33) and dimer-interface (n = 18) residues of mouse RELA
were taken from PDBe interface data and compared with other RHD residues by one-sided
Mann–Whitney U tests. A PyMOL script colours PDB 1VKX, the p50/p65–DNA structure (Chen et
al., 1998), by conservation. Analyses used Python 3.13, Biopython 1.88, pandas 3.0.5, SciPy
1.18.1, matplotlib 3.11.2 and seaborn 0.13.2. Scripts are in `scripts/`.

---

## 3. Results

### 3.1 Dataset and homology

The dataset held 38 sequences: 34 NF-κB/Rel proteins from ten species and four NFATs (Table
1). All five vertebrates had exactly five genes. NCBI Gene lists one zebrafish gene per
paralog, so no extra teleost copies were found. *Drosophila* had three proteins, amphioxus and
sea urchin two each, and *Nematostella* and the sponge one each. *C. elegans* had no protein
with any Rel-homology signature, not even an NFAT. One extra RHD protein each in
*Nematostella* and the sponge was an NFAT and was excluded, as was a 246-residue partial sea
urchin model.

All 29 non-human proteins passed the reciprocal check. Vertebrate proteins matched their own
human ortholog. The invertebrate class I-like proteins and *Nematostella* NF-κB matched NFKB1,
and the class II-like proteins matched REL. The weakest match was Relish to NFKB1 (30.6%
identity over 770 residues).

### 3.2 Domain architecture

All ingroup proteins contained both RHD subdomains (Figure 1). Vertebrate NFKB1 and NFKB2 had
ankyrin repeats and a death domain. RELA, RELB and REL had neither. Amphioxus, sea urchin and
sponge NF-κB had the same class I-like architecture. Relish had ankyrin repeats but no death
domain. Dorsal, Dif and the amphioxus and sea urchin Rel proteins had no ankyrin repeats.
*Nematostella* NF-κB (440 residues) had only an RHD and a short tail, so architecture could
not assign its class.

**Figure 1.** Domain architecture of 38 proteins (34 NF-κB/Rel from ten species, four human
NFATs), drawn to scale from InterPro 111.0 annotations. `figures/fig1_domain_architecture.png`

### 3.3 Phylogeny

The alignment had 402 columns, 231 after trimming. ModelFinder chose Q.insect+G4
(log-likelihood −8037.97; Figure 2). All five vertebrate paralogs formed well-supported clades
(SH-aLRT/UFBoot: NFKB1 95.6/99, NFKB2 99.6/100, RELA 94.1/99, REL 90.3/97, RELB 99.3/100).
RELA and REL were sisters (97.8/99), and NFKB1 and NFKB2 grouped together (93.2/93).

A class II clade (95.6/89) contained vertebrate RELA, REL and RELB with amphioxus Rel, sea
urchin Rel and Dorsal plus Dif (99.2/100). Within it amphioxus Rel was sister to RELB
(88.5/75), but the relationships among the RELB, RELA/REL and Dorsal/Dif groups were
unresolved (0/18). On the class I side, sea urchin NF-κB joined vertebrate NFKB1/2 (50/67),
with amphioxus and sponge NF-κB as successive outer branches (84.1/33, 53.1/61), all weakly
supported. Relish grouped with the class II clade (90.7/76) on the longest branch in the tree
(1.40 substitutions/site), and *Nematostella* NF-κB was sister to that group (78.7/34).

The untrimmed tree (Figure S1) shared 28 of 36 splits with the main tree. It recovered all
paralog clades, RELA+REL (100/100), vertebrate class I (94.9/88), the class II clade
(94.3/95) and sea urchin NF-κB with vertebrate class I (89.3/59). *Nematostella* NF-κB,
sponge NF-κB, sea urchin Rel and amphioxus NF-κB all moved, each with weak support.

**Figure 2.** Maximum-likelihood RHD tree (38 sequences, 231 positions, Q.insect+G4), rooted
on human NFATC1–4. Labels are coloured by lineage, the strip shows class, and branch labels
are SH-aLRT/UFBoot (bold where well supported). `figures/fig2_rhd_tree.png`

**Figure S1.** The same analysis on the untrimmed alignment (402 positions).
`figures/figS1_rhd_tree_untrimmed.png`

### 3.4 Conservation

RHD identity (Figure 3) was highest within a vertebrate paralog (for example 83–100% for
NFKB1 and 72–99% for RELA). It was 46–58% between vertebrate class I and class II proteins,
41–73% between invertebrate and vertebrate proteins, and 21–32% between NF-κB/Rel and NFAT.
The amphioxus, sea urchin, *Nematostella* and sponge NF-κB proteins were 62–70% identical to
human NFKB1. Relish was the most divergent, at most 45% identical to any human protein.

Of 291 RHD columns, 72 were at least 90% identical across the 34 NF-κB/Rel proteins (Figure
4). DNA-contacting residues were more conserved than other RHD residues (mean fraction
identical 0.74 versus 0.58; entropy 0.89 versus 1.66 bits; p = 0.00062), as were
dimer-interface residues (0.76 versus 0.58; p = 0.0034). The most conserved nine-residue
windows (RELA numbering) were 216–224 CDKVQKEDI (0.92), with DNA and dimer contacts; 243–251
DVHRQVAIV (0.88), mostly dimer contacts; and 33–41 RFRYKCEGR (0.87), the DNA-recognition
loop with seven DNA contacts.

**Figure 3.** Pairwise percent identity of the trimmed RHD alignment (38 sequences), ordered
by the tree. `figures/fig3_rhd_identity_heatmap.png`

**Figure 4.** Per-position conservation along the RHD of 34 NF-κB/Rel proteins from ten
species (mouse RELA numbering), with subdomains and interface residues marked.
`figures/fig4_rhd_conservation_profile.png`

---

## 4. Discussion

**Distribution.** NF-κB/Rel proteins were found in every species except *C. elegans*,
matching earlier reports for the sponge (Gauthier & Degnan, 2008; Williams et al., 2020),
*Nematostella* (Sullivan et al., 2007) and the nematode (Graef et al., 2001). All four
predictions held. The nematode result means "not detected under these settings": it rests on
UniProt domain annotation because BLASTP did not complete. Finding no NFAT either suggests
loss of the RHD altogether, but a BLASTP or profile search of the proteome would strengthen
this.

**Class I and class II.** Vertebrate class I and class II paralogs form separate
well-supported groups. The class II clade also contains the amphioxus, sea urchin and fly
class II-like proteins, and these three species each have a class I-like protein too. This
is consistent with the classes separating before the bilaterian ancestor (Gilmore & Wolenski,
2012; Williams & Gilmore, 2020). Support is strong for the class II grouping but weak for the
invertebrate members of class I. Friedman & Hughes (2002) argued that insects and vertebrates
co-opted NF-κB for immunity independently. This analysis does not test function, but it shows
that the class II lineage itself is shared.

**Vertebrate paralogs.** Each vertebrate has one copy of each gene, each paralog forms its
own clade, and amphioxus has one gene per class lying outside the vertebrate pairs. This is
consistent with the five genes arising by duplication after vertebrates split from amphioxus,
as expected from two rounds of whole-genome duplication (Dehal & Boore, 2005; Putnam et al.,
2008). The amphioxus Rel–RELB grouping is not well supported and should not be over-read. No
extra zebrafish copies were found, suggesting teleost duplicates were lost.

**Early-branching animals and Relish.** The sponge NF-κB shares the vertebrate
RHD–ankyrin–death-domain organisation, while *Nematostella* NF-κB lacks the repeats. This
agrees with earlier work and with an ancestral p100/p105-like NF-κB whose repeats were lost
or separated in cnidarians (Gauthier & Degnan, 2008; Sullivan et al., 2007; Williams &
Gilmore, 2020; Glass et al., 2026). The tree could not place these proteins with confidence,
since one ~230-position domain carries little signal for divergences this old. Relish has class
I architecture and matches NFKB1, yet grouped with class II on the longest branch, weakly in
the robustness tree (30/58). Long-branch attraction (Bergsten, 2005) is the likely cause.

**Conservation.** DNA- and dimer-contacting residues are the most conserved parts of the
RHD, and the conserved RFRYKCEGR window is the DNA-recognition loop seen in the p50 and
p50/p65 structures (Ghosh et al., 1995; Müller et al., 1995; Chen et al., 1998). Its
conservation from sponge to human fits functional studies showing that sponge and protist
NF-κBs bind κB-like sites (Williams et al., 2020; Williams et al., 2021).

**Limitations.** One genome per lineage was used, and nine sequences are predicted models.
The reciprocal check used nine human RHD proteins, not the whole proteome. The tree uses the
RHD alone, and the NFAT outgroup is distant (3.66 substitutions/site), which can distort
early-branching placements. Interface residues come from mouse RELA structures only. A
sequence analysis cannot show DNA binding or function.

---

## 5. Conclusion

NF-κB/Rel proteins were detected in every sampled animal lineage except the nematode. The
five vertebrate genes form well-supported paralog clades consistent with duplication after
the split from amphioxus. The class II lineage, and probably class I, predates the bilaterian
ancestor, and the DNA- and dimer-contacting residues are the most conserved parts of the RHD.
The deepest relationships remain unresolved. Next steps are to complete the BLASTP searches,
add unicellular holozoans and NFAT5, and test the deep nodes with full-length or
structure-informed alignments.

---

## References

Altschul SF, Madden TL, Schäffer AA, et al. (1997). Gapped BLAST and PSI-BLAST: a new
generation of protein database search programs. *Nucleic Acids Research* 25(17):3389–3402.
doi:10.1093/nar/25.17.3389


Bergsten J (2005). A review of long-branch attraction. *Cladistics* 21(2):163–193.
doi:10.1111/j.1096-0031.2005.00059.x

Blum M, Andreeva A, Florentino LC, et al. (2025). InterPro: the protein sequence
classification resource in 2025. *Nucleic Acids Research* 53(D1):D444–D456.
doi:10.1093/nar/gkae1082

Camacho C, Coulouris G, Avagyan V, et al. (2009). BLAST+: architecture and applications.
*BMC Bioinformatics* 10:421. doi:10.1186/1471-2105-10-421

Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009). trimAl: a tool for automated
alignment trimming in large-scale phylogenetic analyses. *Bioinformatics* 25(15):1972–1973.
doi:10.1093/bioinformatics/btp348

Chen FE, Huang DB, Chen YQ, Ghosh G (1998). Crystal structure of p50/p65 heterodimer of
transcription factor NF-κB bound to DNA. *Nature* 391(6665):410–413. doi:10.1038/34956

Cock PJ, Antao T, Chang JT, et al. (2009). Biopython: freely available Python tools for
computational molecular biology and bioinformatics. *Bioinformatics* 25(11):1422–1423.
doi:10.1093/bioinformatics/btp163

Dehal P, Boore JL (2005). Two rounds of whole genome duplication in the ancestral
vertebrate. *PLoS Biology* 3(10):e314. doi:10.1371/journal.pbio.0030314

Friedman R, Hughes AL (2002). Molecular evolution of the NF-κB signaling system.
*Immunogenetics* 53(10–11):964–974. doi:10.1007/s00251-001-0399-3

Gauthier M, Degnan BM (2008). The transcription factor NF-κB in the demosponge *Amphimedon
queenslandica*: insights on the evolutionary origin of the Rel homology domain.
*Development Genes and Evolution* 218(1):23–32. doi:10.1007/s00427-007-0197-5

Ghosh G, van Duyne G, Ghosh S, Sigler PB (1995). Structure of NF-κB p50 homodimer bound to
a κB site. *Nature* 373(6512):303–310. doi:10.1038/373303a0

Gilmore TD (2006). Introduction to NF-κB: players, pathways, perspectives. *Oncogene*
25(51):6680–6684. doi:10.1038/sj.onc.1209954

Gilmore TD, Wolenski FS (2012). NF-κB: where did it come from and why? *Immunological
Reviews* 246(1):14–35. doi:10.1111/j.1600-065X.2012.01096.x

Glass BH, Abraham T, Siggers T, Davies SW, Gilmore TD (2026). NF-κB: a diverse and
multifunctional transcription factor in holozoans. *Molecular Biology and Evolution*
43(4):msag059. doi:10.1093/molbev/msag059

Graef IA, Gastier JM, Francke U, Crabtree GR (2001). Evolutionary relationships among Rel
domains indicate functional diversification by recombination. *PNAS* 98(10):5740–5745.
doi:10.1073/pnas.101602398

Guindon S, Dufayard JF, Lefort V, et al. (2010). New algorithms and methods to estimate
maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. *Systematic Biology*
59(3):307–321. doi:10.1093/sysbio/syq010

Hayden MS, Ghosh S (2008). Shared principles in NF-κB signaling. *Cell* 132(3):344–362.
doi:10.1016/j.cell.2008.01.020

Hayden MS, Ghosh S (2012). NF-κB, the first quarter-century: remarkable progress and
outstanding questions. *Genes & Development* 26(3):203–234. doi:10.1101/gad.183434.111

Hetru C, Hoffmann JA (2009). NF-κB in the immune response of *Drosophila*. *Cold Spring
Harbor Perspectives in Biology* 1(6):a000232. doi:10.1101/cshperspect.a000232

Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: improving the
ultrafast bootstrap approximation. *Molecular Biology and Evolution* 35(2):518–522.
doi:10.1093/molbev/msx281

Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast
model selection for accurate phylogenetic estimates. *Nature Methods* 14(6):587–589.
doi:10.1038/nmeth.4285

Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7:
improvements in performance and usability. *Molecular Biology and Evolution* 30(4):772–780.
doi:10.1093/molbev/mst010


Minh BQ, Schmidt HA, Chernomor O, et al. (2020). IQ-TREE 2: new models and efficient methods
for phylogenetic inference in the genomic era. *Molecular Biology and Evolution*
37(5):1530–1534. doi:10.1093/molbev/msaa015

Moreno-Hagelsieb G, Latimer K (2008). Choosing BLAST options for better detection of
orthologs as reciprocal best hits. *Bioinformatics* 24(3):319–324.
doi:10.1093/bioinformatics/btm585

Müller CW, Rey FA, Sodeoka M, Verdine GL, Harrison SC (1995). Structure of the NF-κB p50
homodimer bound to DNA. *Nature* 373(6512):311–317. doi:10.1038/373311a0

Oeckinghaus A, Ghosh S (2009). The NF-κB family of transcription factors and its
regulation. *Cold Spring Harbor Perspectives in Biology* 1(4):a000034.
doi:10.1101/cshperspect.a000034

Pujol N, Link EM, Liu LX, et al. (2001). A reverse genetic analysis of components of the
Toll signaling pathway in *Caenorhabditis elegans*. *Current Biology* 11(11):809–821.
doi:10.1016/s0960-9822(01)00241-x

Putnam NH, Butts T, Ferrier DE, et al. (2008). The amphioxus genome and the evolution of the
chordate karyotype. *Nature* 453(7198):1064–1071. doi:10.1038/nature06967

Sullivan JC, Kalaitzidis D, Gilmore TD, Finnerty JR (2007). Rel homology domain-containing
transcription factors in the cnidarian *Nematostella vectensis*. *Development Genes and
Evolution* 217(1):63–72. doi:10.1007/s00427-006-0111-6

UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic
Acids Research* 53(D1):D609–D617. doi:10.1093/nar/gkae1010

Williams LM, Gilmore TD (2020). Looking down on NF-κB. *Molecular and Cellular Biology*
40(15):e00104-20. doi:10.1128/MCB.00104-20

Williams LM, Inge MM, Mansfield KM, et al. (2020). Transcription factor NF-κB in a basal
metazoan, the sponge, has conserved and unique sequences, activities, and regulation.
*Developmental and Comparative Immunology* 104:103559. doi:10.1016/j.dci.2019.103559

Williams LM, Sridhar S, Samaroo J, et al. (2021). Comparison of NF-κB from the protists
*Capsaspora owczarzaki* and *Acanthoeca spectabilis* reveals extensive evolutionary
diversification of this transcription factor. *Communications Biology* 4(1):1404.
doi:10.1038/s42003-021-02924-2


Yuan S, Zhang J, Zhang L, et al. (2013). The archaic roles of the amphioxus NF-κB/IκB
complex in innate immune responses. *Journal of Immunology* 191(3):1220–1230.
doi:10.4049/jimmunol.1203527

---

---

---

## Supplementary material

- S1: `data/metadata.csv` (all sequences, accessions, sources, download dates)
- S2: homology tables `blast/forward_search_rhd_signatures_2026-12-08.tsv` and
  `blast/reciprocal_check_vs_human_RHD_set.tsv`
- S3: domain table `domains/domain_summary.tsv`
- S4: alignments `alignment/rhd_aligned_mafft_linsi.fasta` (untrimmed) and
  `alignment/rhd_trimmed.fasta`
- S5: trees `phylogeny/rhd_tree.rooted.nwk` and `phylogeny/rhd_tree_untrimmed.rooted.nwk`
- S6: conservation `conservation/rhd_conservation_profile.csv`,
  `conservation/rhd_identity_matrix.csv`, `conservation/color_1VKX_by_conservation.pml`

## Outstanding before submission

- Re-run the BLASTP searches (`blast/blast_jobs_2026-12-08.tsv`) and add an E-value table if
  required.
- Render the structure figure by running `conservation/color_1VKX_by_conservation.pml` in
  PyMOL (optional Figure 5).
