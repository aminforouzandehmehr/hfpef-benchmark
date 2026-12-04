# Gene sets in data/genesets/pathway_gene_sets.csv

The file lists eight sets: five from MSigDB (mouse, through the R package msigdbr) and three curated by the author.
It is the "panel of eight sets" used in the earlier analysis of these data (the bioRxiv preprint) and is
reused here only as a small reference panel. The main analyses use all 50 MSigDB Hallmark sets and Gene
Ontology Biological Process sets of 15 to 500 genes, which `msigdbr` supplies when the scripts run.

## MSigDB sets

HALLMARK_INFLAMMATORY_RESPONSE, HALLMARK_OXIDATIVE_PHOSPHORYLATION, HALLMARK_TGF_BETA_SIGNALING and
HALLMARK_TNFA_SIGNALING_VIA_NFKB (Hallmark collection, CC BY 4.0), and GOBP_COLLAGEN_FIBRIL_ORGANIZATION
(Gene Ontology: Biological Process). Each set was cut to the genes measured in GSE284354, and a set was kept
when at least 10 genes remained.

## Curated sets

The three starting lists below were written by the author and are recorded in the author's original setup
script. The manuscript cites Saucerman et al. 2019, Bers 2002, Eisner et al. 2017 and Landstrom et al. 2017
as background for these sets (references 25 to 28). Each list was cut to the genes
measured in GSE284354 (52,208 genes, upper-case mouse symbols), and a set was kept when at least 8 genes remained.
The file holds the lists after this cut.

| Set | Starting list | Genes in the file |
|---|---|---|
| ECC (excitation-contraction coupling) | RYR2, ATP2A2, PLN, CASQ2, SLC8A1, CACNA1C, CACNB2, CACNA2D1, TRDN, JPH2, FKBP1B, CAMK2D, CALM1, CALM2, CALM3, PPP1R1A, PPP1R3C, ATP1A1, ATP1A2, ATP1B1, ANK2, KCNJ2, SCN5A (23) | 23, none removed |
| Ion_Channels | SCN5A, SCN1B, SCN2B, KCNH2, KCNQ1, KCNE1, KCNE2, KCNJ2, KCNJ3, KCNJ5, KCNA4, KCND2, KCND3, KCNIP2, HCN4, CACNA1C, CACNB2, CACNA2D1, CACNA1D, TRPM4, CLCN3, SLC8A1, ATP1A1, ATP1A2 (24) | 24, none removed |
| Mechanotransduction | PIEZO1, PIEZO2, TRPV4, ITGB1, ITGA5, ITGAV, PXN, TLN1, TLN2, VCL, FLNA, ACTN1, ACTN4, RHOA, ROCK1, ROCK2, CDC42, RAC1, YAP1, WWTR1, TEAD1, TEAD4, CTGF, CYR61, ANKRD1, TAGLN, MYH9, MYLK, TGFB1, TGFBR1, TGFBR2, SMAD2, SMAD3, SMAD4 (34) | 32; CTGF and CYR61 removed |

CTGF and CYR61 were removed because the measured data use their current mouse symbols, Ccn2 and Ccn1, so the
old names were not found. The two genes were not added back under the new names.
