# Gene Expression Data Analysis

Weighted gene co-expression network analysis (WGCNA) of TCGA-BRCA tumour transcriptomes for the multi-omics PAM50 subtype project (Basal, Her2, LumA, LumB). The repository holds one R pipeline per RNA species (mRNA, lncRNA, miRNA), their figures, module and hub-gene tables, GO enrichment results and the written reports. Module eigengenes and VST expression from these runs are the co-expression (`coe`, `lnccoe`, `mircoe`), hub-gene and expression inputs of the downstream classifiers in [Breast-Cancer-Classification](https://github.com/prathams23-boop/Breast-Cancer-Classification).

Work carried out as an intern (since May 2026) at the International Institute of Information Technology (IIIT), Hyderabad, under the supervision of Prof. Nita Parekh.

## Cohort and inputs

All three pipelines run on the same 963 primary-tumour samples (16-character TCGA barcodes), supplied as raw count matrices already filtered upstream. PAM50 composition: Basal 170, Her2 75, LumA 528, LumB 190 (the submitted label "TNBC" is the Basal class and is relabelled in the scripts).

| Species | Input file (not tracked) | Features | Zero fraction |
| --- | --- | --- | --- |
| mRNA | `mRNA_filter1.xlsx` | 8,692 genes, versioned Ensembl IDs | 5.1% |
| lncRNA | `lncRNA_filter1.xlsx` | 4,115 lncRNAs, dot-separated symbols | 17.2% |
| miRNA | `miRNA_filter1v2.xlsx` (labels from `DEmiRs_271_TvsN_subtype_common_samples_normalized.xlsx`) | 271 miRNAs | |

## Method

1. Normalisation: DESeq2 with an intercept-only design (`~ 1`), used only for median-of-ratios size factors and the dispersion fit, followed by a blind variance-stabilising transform. lncRNA reuses the mRNA size factors (`mrna_size_factors.rds`), because its sparse, low-depth counts give unstable size-factor estimates. miRNA estimates its own and falls back through VST fit types if the parametric fit fails.
2. Gene filtering: none applied in the current runs (`MIN_COUNT`, `MIN_FRAC`, `N_GENES_WGCNA` set to `NA`); a MAD histogram is produced as a diagnostic.
3. Sample screening: `goodSamplesGenes` and an average-linkage sample dendrogram; no outliers were cut.
4. Soft threshold: `pickSoftThreshold` over powers 1 to 10 and 12 to 20, separately for signed and unsigned networks.
5. Network construction: `blockwiseModules` in a single block (`maxBlockSize = 12000`), signed and unsigned, with signed TOM for the signed network.
6. Downstream: module eigengenes (grey excluded), module-trait correlation against one-hot PAM50, GO enrichment (clusterProfiler), and hub genes ranked by signed kME restricted to each module's assigned members.

The signed network is the one carried forward to the classifiers.

| Species | Signed power | Signed modules | Hub table |
| --- | --- | --- | --- |
| mRNA | 14 | 11 (deepSplit 1, minModuleSize 50) | top 20 per module, 220 genes |
| lncRNA | 12 | 10 | top 20 per module, 200 lncRNAs |
| miRNA | selected for R2 >= 0.80 and mean connectivity >= 5 | 3 (minModuleSize 10) | top 10 per module, 30 miRNAs |

The miRNA pipeline additionally runs a guilt-by-association GO analysis through correlated mRNAs and a cross-modality correlation between miRNA and mRNA module eigengenes.

## Repository structure

```
mRNA WGCNA/
    mRNA_WGCNA.R                    pipeline
    exp_labels.csv                  barcode and subtype for the 963 samples
    figures/                        soft threshold, dendrograms, eigengene heatmaps, module-trait
    hub_genes/                      signed and unsigned top-20 hubs, annotated hubs, annotation script
    enrich/                         GO BP / CC / MF per module, signed and unsigned
    mRNA_WGCNA_Report (1).pdf
lncRNA WGCNA/
    lncRNA_WGCNA.R
    figures/  hub_genes/  enrich/
    lncRNA_WGCNA_Report (1).pdf
miRNA WGCNA/
    miRNA_WGCNA.R
    figures/                        includes mirna_vs_mrna_module_correlation.png
    tables/                         module assignment, membership, sizes, trait correlations,
                                    soft-threshold fits, miRNA-mRNA partners, mircoe_features.csv
    hub_genes/  enrich/             (GBA_positive, GBA_negative)
    R_data_miRNA/                   TOM blocks and session image
Reports and Guides/
    WGCNA_Protocol.pdf              reference protocol followed
    WGCNA_Tutorial_Downloads.R      package installation
    mRNA and lncRNA reports
miRNA_filter1v2.xlsx                miRNA raw counts
LICENSE                             MIT
```


## Requirements

R 4.0 or later with DESeq2, WGCNA, clusterProfiler, org.Hs.eg.db, matrixStats, readxl, gplots, ggplot2 and dplyr. `Reports and Guides/WGCNA_Tutorial_Downloads.R` installs them.

## Not yet included

- DNA methylation: no co-methylation analysis yet.
- Copy number alteration (CNA): not processed in this repository.
- Somatic mutation (SNV): not processed in this repository; the updated SNV matrix is handled on the classifier side.

