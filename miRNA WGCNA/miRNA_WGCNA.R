
# WGCNA pipeline for TCGA-BRCA miRNA expression data
# tumour-only cohort (963 samples), PAM50 subtype used as sample trait
#
# Input: 271 tumour-vs-normal differentially expressed miRNAs,
#        DESeq2-normalised counts (linear scale, NOT log-transformed)




library(readxl)
library(WGCNA)
library(matrixStats)
library(gplots)
library(ggplot2)
library(dplyr)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()



MIRNA_XLSX   <- "/Users/PrathamShah/Desktop/IIITH/Codes/WGCNA_Pipeline/Gene_Expression_Data_Analysis/DEmiRs_271_TvsN_subtype_common_samples_normalized.xlsx"
OUT_DIR      <- "/Users/PrathamShah/Desktop/IIITH/Codes/WGCNA_Pipeline/Gene_Expression_Data_Analysis/miRNA WGCNA"


MRNA_VST_RDS <- "/Users/PrathamShah/Desktop/IIITH/Codes/WGCNA_Pipeline/Gene_Expression_Data_Analysis/mRNA WGCNA/R_data_mrna_2/mrna_vst_all_expressed.rds"
MRNA_ME_RDS  <- "/Users/PrathamShah/Desktop/IIITH/Codes/WGCNA_Pipeline/Gene_Expression_Data_Analysis/mRNA WGCNA/R_data_mrna_2/mrna_MEs_signed.rds"

# optional sparse-feature filter: drop miRNAs that are zero in more than
# this fraction of samples. NA = disabled (the file is already a DE set)
MAX_ZERO_FRAC <- NA

# power selection: lowest power reaching R2_TARGET while keeping mean
# connectivity at or above MIN_MEAN_K. 
R2_TARGET    <- 0.80
MIN_MEAN_K   <- 5

# module detection, sized for a 271-feature network
MIN_MODULE_SIZE <- 10
DEEP_SPLIT      <- 2
MERGE_CUT       <- 0.25
MAX_BLOCK_SIZE  <- 12000

N_HUBS        <- 10    
GBA_TOP_GENES <- 200 

dir.create(OUT_DIR, showWarnings = FALSE)
for (sub in c("figures", "tables", "enrich", "hub_genes", "R_data_miRNA")) {
  dir.create(file.path(OUT_DIR, sub), showWarnings = FALSE)
}



mir_raw <- as.data.frame(read_excel(MIRNA_XLSX, sheet = 1))
cat("Raw dimensions (samples x columns):", dim(mir_raw), "\n")

rownames(mir_raw) <- mir_raw[[1]]
mir_raw[[1]] <- NULL

stopifnot("Subtypes" %in% colnames(mir_raw))
stopifnot(!any(duplicated(rownames(mir_raw))))

subtype_mir <- mir_raw$Subtypes
names(subtype_mir) <- rownames(mir_raw)
subtype_mir[subtype_mir == "TNBC"] <- "Basal"   # cosmetic rename, as in the other modalities
print(table(subtype_mir))

norm_mir <- as.matrix(mir_raw[, setdiff(colnames(mir_raw), "Subtypes"), drop = FALSE])
mode(norm_mir) <- "numeric"
cat("Normalised count matrix (samples x miRNAs):", dim(norm_mir), "\n")






cat("NA:", sum(is.na(norm_mir)),
    "| negative:", sum(norm_mir < 0),
    "| zero fraction:", round(mean(norm_mir == 0), 4), "\n")
cat("Range:", min(norm_mir), "to", round(max(norm_mir)), "| median:", round(median(norm_mir), 2), "\n")
cat("Fraction of non-integer values:",
    round(mean(abs(norm_mir - round(norm_mir)) > 1e-6), 3),
    " (raw counts would be 0)\n")

# check 1: re-run median-of-ratios. On raw counts the factors vary a lot;
# on already-normalised counts they collapse to a single constant.
all_pos    <- colSums(norm_mir == 0) == 0
log_m      <- log(norm_mir[, all_pos])
geo_means  <- colMeans(log_m)
recheck_sf <- exp(apply(sweep(log_m, 2, geo_means), 1, median))
cat("miRNAs non-zero in every sample:", sum(all_pos), "\n")
cat("Re-estimated size factors: min", round(min(recheck_sf), 4),
    "max", round(max(recheck_sf), 4),
    "  (a constant => already median-of-ratios normalised)\n")

# check 2: each non-zero value should be an integer multiple of the
# sample's smallest non-zero value, since value = raw_count / size_factor
int_mult <- apply(norm_mir, 1, function(x) {
  nz <- x[x > 0]; r <- nz / min(nz)
  mean(abs(r - round(r)) < 1e-3)
})
cat("Samples where every non-zero value is an integer multiple of the sample minimum:",
    sum(int_mult == 1), "of", nrow(norm_mir), "\n")

# check 3: scale. Linear-scale counts show variance tracking the mean.
mu  <- colMeans(norm_mir); sdv <- colSds(norm_mir)
cat("cor(log mean, log variance), linear scale:",
    round(cor(log(mu), log(sdv^2)), 3), " (near 1 => needs a log transform)\n")


# log transform
# log2(x + 1) on normalised counts is what DESeq2::normTransform() does.
# VST is not used because it needs raw integer counts.

log_mir <- log2(norm_mir + 1)

cat("cor(mean, sd) after log2(x+1):",
    round(cor(colMeans(log_mir), colSds(log_mir)), 3),
    " (near 0 => variance roughly stabilised)\n")

png(file.path(OUT_DIR, "figures", "mirna_mean_variance.png"),
    width = 1600, height = 800, res = 150)
par(mfrow = c(1, 2))
plot(log10(mu + 1), log10(sdv^2 + 1), pch = 19, cex = 0.5,
     xlab = "log10 mean (normalised counts)", ylab = "log10 variance",
     main = "miRNA, linear scale")
plot(colMeans(log_mir), colSds(log_mir), pch = 19, cex = 0.5,
     xlab = "mean log2(x + 1)", ylab = "SD log2(x + 1)",
     main = "miRNA, after log2(x + 1)")
par(mfrow = c(1, 1))
dev.off()

# optional sparse feature filter

zero_frac <- colMeans(norm_mir == 0)
cat("\nmiRNAs zero in >50% of samples:", sum(zero_frac > 0.5),
    "| >80%:", sum(zero_frac > 0.8), "\n")
print(round(sort(zero_frac, decreasing = TRUE)[1:6], 3))

if (is.na(MAX_ZERO_FRAC)) {
  cat("Sparse-feature filter disabled, keeping all", ncol(log_mir), "miRNAs\n")
} else {
  keep <- zero_frac <= MAX_ZERO_FRAC
  cat("Dropping", sum(!keep), "miRNAs with zero fraction >", MAX_ZERO_FRAC, "\n")
  log_mir <- log_mir[, keep]
}

datExpr_mir <- log_mir   # samples x miRNAs, WGCNA orientation
saveRDS(datExpr_mir, file.path(OUT_DIR, "R_data_miRNA", "mirna_log2_matrix.rds"))




gsg_mir <- goodSamplesGenes(datExpr_mir, verbose = 3)
if (!gsg_mir$allOK) {
  cat("Removing", sum(!gsg_mir$goodGenes), "miRNAs and",
      sum(!gsg_mir$goodSamples), "samples flagged by goodSamplesGenes\n")
  datExpr_mir <- datExpr_mir[gsg_mir$goodSamples, gsg_mir$goodGenes]
}

sampleTree_mir <- hclust(dist(datExpr_mir), method = "average")
png(file.path(OUT_DIR, "figures", "mirna_sample_clustering.png"),
    width = 2400, height = 900, res = 150)
plot(sampleTree_mir, main = "miRNA sample clustering (outlier detection)",
     sub = "", xlab = "", labels = FALSE, cex.main = 1.4)
CUT_HEIGHT_MIR <- NA   # set numerically after inspecting the plot
if (!is.na(CUT_HEIGHT_MIR)) abline(h = CUT_HEIGHT_MIR, col = "red", lty = 2)
dev.off()

if (!is.na(CUT_HEIGHT_MIR)) {
  clust_mir    <- cutreeStatic(sampleTree_mir, cutHeight = CUT_HEIGHT_MIR, minSize = 10)
  keep_samples <- clust_mir == names(sort(table(clust_mir[clust_mir != 0]), decreasing = TRUE))[1]
  cat("Dropping", sum(!keep_samples), "outlier samples\n")
  datExpr_mir  <- datExpr_mir[keep_samples, ]
}

subtype_mir <- subtype_mir[rownames(datExpr_mir)]
cat("Final cohort:", nrow(datExpr_mir), "samples,", ncol(datExpr_mir), "miRNAs\n")


# sft selection

powers <- c(1:10, seq(from = 12, to = 20, by = 2))

sft_mir_signed   <- pickSoftThreshold(datExpr_mir, powerVector = powers,
                                      networkType = "signed",   verbose = 5)
sft_mir_unsigned <- pickSoftThreshold(datExpr_mir, powerVector = powers,
                                      networkType = "unsigned", verbose = 5)

print(sft_mir_signed$fitIndices)
print(sft_mir_unsigned$fitIndices)
write.csv(sft_mir_signed$fitIndices,
          file.path(OUT_DIR, "tables", "mirna_sft_signed.csv"), row.names = FALSE)
write.csv(sft_mir_unsigned$fitIndices,
          file.path(OUT_DIR, "tables", "mirna_sft_unsigned.csv"), row.names = FALSE)

plot_sft <- function(sft, label) {
  fi <- sft$fitIndices
  r2 <- -sign(fi[, 3]) * fi[, 2]
  plot(fi[, 1], r2, type = "n", xlab = "Soft Threshold (power)",
       ylab = "Scale Free Topology Model Fit, signed R^2",
       main = paste0("Scale independence (miRNA, ", label, ")"))
  text(fi[, 1], r2, labels = fi[, 1], cex = 0.9, col = "red")
  abline(h = 0.90, col = "red", lty = 2)
  abline(h = R2_TARGET, col = "blue", lty = 3)
}
plot_k <- function(sft, label) {
  fi <- sft$fitIndices
  plot(fi[, 1], fi[, 5], type = "n", xlab = "Soft Threshold (power)",
       ylab = "Mean Connectivity",
       main = paste0("Mean connectivity (miRNA, ", label, ")"))
  text(fi[, 1], fi[, 5], labels = fi[, 1], cex = 0.9, col = "red")
  abline(h = MIN_MEAN_K, col = "grey40", lty = 2)
}

png(file.path(OUT_DIR, "figures", "mirna_soft_threshold.png"),
    width = 2000, height = 1600, res = 160)
par(mfrow = c(2, 2))
plot_sft(sft_mir_unsigned, "Unsigned"); plot_sft(sft_mir_signed, "Signed")
plot_k(sft_mir_unsigned, "Unsigned");   plot_k(sft_mir_signed, "Signed")
par(mfrow = c(1, 1))
dev.off()

# Lowest power meeting both R^2 >= target and mean k >= floor.
# If none does, take the best R^2 among powers that still meet the floor.
# If even that set is empty, take power 1 and warn.
pick_power <- function(sft, target, min_k) {
  fi <- sft$fitIndices
  r2 <- -sign(fi[, 3]) * fi[, 2]
  k  <- fi[, 5]
  cat("  max R^2", round(max(r2), 3), "at power", fi[which.max(r2), 1], "\n")
  both <- which(r2 >= target & k >= min_k)
  if (length(both) > 0) return(fi[min(both), 1])
  enough_k <- which(k >= min_k)
  if (length(enough_k) == 0) {
    cat("  no power keeps mean k >=", min_k, "; using power 1\n")
    return(fi[1, 1])
  }
  best <- enough_k[which.max(r2[enough_k])]
  cat("  R^2 target not met with mean k >=", min_k,
      "; best compromise is power", fi[best, 1],
      "(R^2 =", round(r2[best], 3), ", mean k =", round(k[best], 2), ")\n")
  fi[best, 1]
}

cat("Signed:\n");   power_mir_signed   <- pick_power(sft_mir_signed,   R2_TARGET, MIN_MEAN_K)
cat("Unsigned:\n"); power_mir_unsigned <- pick_power(sft_mir_unsigned, R2_TARGET, MIN_MEAN_K)
cat("Chosen power, signed:", power_mir_signed, "| unsigned:", power_mir_unsigned, "\n")

# manual override after inspecting the plots
# power_mir_signed   <- 6
# power_mir_unsigned <- 3


# network construction


cor <- WGCNA::cor

netwk_mir_signed <- blockwiseModules(
  datExpr_mir,
  power           = power_mir_signed,
  networkType     = "signed",
  TOMType         = "signed",
  deepSplit       = DEEP_SPLIT,
  minModuleSize   = MIN_MODULE_SIZE,
  mergeCutHeight  = MERGE_CUT,
  maxBlockSize    = MAX_BLOCK_SIZE,
  numericLabels   = TRUE,
  saveTOMs        = TRUE,
  saveTOMFileBase = file.path(OUT_DIR, "R_data_miRNA", "mirna_signed_TOM"),
  verbose         = 3
)

netwk_mir_unsigned <- blockwiseModules(
  datExpr_mir,
  power           = power_mir_unsigned,
  networkType     = "unsigned",
  TOMType         = "unsigned",
  deepSplit       = DEEP_SPLIT,
  minModuleSize   = MIN_MODULE_SIZE,
  mergeCutHeight  = MERGE_CUT,
  maxBlockSize    = MAX_BLOCK_SIZE,
  numericLabels   = TRUE,
  saveTOMs        = TRUE,
  saveTOMFileBase = file.path(OUT_DIR, "R_data_miRNA", "mirna_unsigned_TOM"),
  verbose         = 3
)

cat("Signed blocks:", length(netwk_mir_signed$blockGenes),
    "| Unsigned blocks:", length(netwk_mir_unsigned$blockGenes), "\n")

colors_mir_signed   <- labels2colors(netwk_mir_signed$colors)
colors_mir_unsigned <- labels2colors(netwk_mir_unsigned$colors)
names(colors_mir_signed)   <- colnames(datExpr_mir)
names(colors_mir_unsigned) <- colnames(datExpr_mir)

cat("Signed module sizes:\n");   print(table(colors_mir_signed))
cat("Unsigned module sizes:\n"); print(table(colors_mir_unsigned))
cat("Grey fraction, signed:",   round(mean(colors_mir_signed   == "grey"), 3),
    "| unsigned:",              round(mean(colors_mir_unsigned == "grey"), 3), "\n")

write.csv(as.data.frame(table(colors_mir_signed)),
          file.path(OUT_DIR, "tables", "mirna_module_sizes_signed.csv"), row.names = FALSE)
write.csv(as.data.frame(table(colors_mir_unsigned)),
          file.path(OUT_DIR, "tables", "mirna_module_sizes_unsigned.csv"), row.names = FALSE)
write.csv(data.frame(miRNA          = colnames(datExpr_mir),
                     ModuleSigned   = colors_mir_signed,
                     ModuleUnsigned = colors_mir_unsigned),
          file.path(OUT_DIR, "tables", "mirna_module_assignment.csv"), row.names = FALSE)


# dendrograms
# labels are drawn: with 271 leaves the miRNA names are readable and show
# directly which genomic clusters fall into the same module

draw_dendro <- function(netwk, colors_vec, label, power, file) {
  png(file, width = 3000, height = 1400, res = 160)
  plotDendroAndColors(
    netwk$dendrograms[[1]],
    colors_vec[netwk$blockGenes[[1]]],
    "Module colours",
    main = paste0("miRNA Network - ", label, " (power ", power, ")"),
    dendroLabels = colnames(datExpr_mir)[netwk$blockGenes[[1]]],
    cex.dendroLabels = 0.35, hang = 0.03,
    addGuide = TRUE, guideHang = 0.05
  )
  dev.off()
}
draw_dendro(netwk_mir_signed,   colors_mir_signed,   "SIGNED",   power_mir_signed,
            file.path(OUT_DIR, "figures", "mirna_dendrogram_signed.png"))
draw_dendro(netwk_mir_unsigned, colors_mir_unsigned, "UNSIGNED", power_mir_unsigned,
            file.path(OUT_DIR, "figures", "mirna_dendrogram_unsigned.png"))


# module eigengenes and heatmaps

get_MEs <- function(colors_vec) {
  MEs <- moduleEigengenes(datExpr_mir, colors = colors_vec)$eigengenes
  MEs <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]
  MEs <- orderMEs(MEs)
  colnames(MEs) <- gsub("^ME", "", colnames(MEs))
  MEs
}
MEs_mir_signed   <- get_MEs(colors_mir_signed)
MEs_mir_unsigned <- get_MEs(colors_mir_unsigned)

draw_me_heatmap <- function(MEs, label, file) {
  if (ncol(MEs) < 2) { cat("Fewer than 2 modules in", label, "network; skipping heatmap\n"); return(invisible()) }
  png(file, width = 1400, height = 1200, res = 150)
  heatmap.2(cor(MEs), main = paste0("miRNA Module Correlation\n(", label, ")"),
            trace = "none", col = colorRampPalette(c("blue", "white", "red"))(50),
            key = TRUE, key.title = "Correlation", key.xlab = "Value",
            density.info = "none", denscol = NA)
  dev.off()
}
draw_me_heatmap(MEs_mir_signed,   "SIGNED",   file.path(OUT_DIR, "figures", "mirna_heatmap_signed.png"))
draw_me_heatmap(MEs_mir_unsigned, "UNSIGNED", file.path(OUT_DIR, "figures", "mirna_heatmap_unsigned.png"))

saveRDS(MEs_mir_signed,   file.path(OUT_DIR, "R_data_miRNA", "mirna_MEs_signed.rds"))
saveRDS(MEs_mir_unsigned, file.path(OUT_DIR, "R_data_miRNA", "mirna_MEs_unsigned.rds"))


# module trait relationships

subtype_factor <- factor(subtype_mir[rownames(datExpr_mir)])
trait_mat <- model.matrix(~ 0 + subtype_factor)
colnames(trait_mat) <- levels(subtype_factor)
rownames(trait_mat) <- rownames(datExpr_mir)

module_trait_analysis <- function(MEs, traits, tag) {
  mtCor <- cor(MEs, traits, use = "pairwise.complete.obs")
  mtP   <- corPvalueStudent(mtCor, nrow(MEs))
  textMatrix <- paste0(signif(mtCor, 2), "\n(", signif(mtP, 1), ")")
  dim(textMatrix) <- dim(mtCor)
  
  png(file.path(OUT_DIR, "figures", paste0("mirna_module_trait_", tag, ".png")),
      width = 1600, height = 1400, res = 150)
  par(mar = c(6, 9, 3, 3))
  labeledHeatmap(Matrix = mtCor, xLabels = colnames(traits),
                 yLabels = paste0("ME", rownames(mtCor)), ySymbols = rownames(mtCor),
                 colorLabels = FALSE, colors = blueWhiteRed(50),
                 textMatrix = textMatrix, setStdMargins = FALSE,
                 cex.text = 0.7, zlim = c(-1, 1),
                 main = paste0("Module-Subtype Relationships (miRNA, ", tag, ")"))
  dev.off()
  
  out  <- as.data.frame(mtCor); colnames(out)  <- paste0("cor_", colnames(out))
  outP <- as.data.frame(mtP);   colnames(outP) <- paste0("p_",   colnames(outP))
  res  <- cbind(Module = rownames(mtCor), out, outP)
  write.csv(res, file.path(OUT_DIR, "tables", paste0("mirna_module_trait_", tag, ".csv")),
            row.names = FALSE)
  res
}

mt_mir_signed   <- module_trait_analysis(MEs_mir_signed,   trait_mat, "signed")
mt_mir_unsigned <- module_trait_analysis(MEs_mir_unsigned, trait_mat, "unsigned")
print(mt_mir_signed)


# hub mirnas

extract_hubs <- function(MEs, colors_vec, tag) {
  MM <- as.data.frame(cor(datExpr_mir, MEs, use = "pairwise.complete.obs"))
  write.csv(cbind(miRNA = rownames(MM), Module = colors_vec[rownames(MM)], round(MM, 4)),
            file.path(OUT_DIR, "tables", paste0("mirna_module_membership_", tag, ".csv")),
            row.names = FALSE)
  
  hub_list <- list()
  for (mod in colnames(MM)) {
    members <- names(colors_vec)[colors_vec == mod]
    kme     <- setNames(MM[members, mod], members)
    top     <- sort(kme, decreasing = TRUE)[1:min(N_HUBS, length(kme))]
    hub_list[[mod]] <- data.frame(Module = mod, miRNA = names(top),
                                  kME = round(as.numeric(top), 4))
    cat("  Module", mod, "(", length(members), "miRNAs ) top hub:",
        names(top)[1], "(kME =", round(top[1], 3), ")\n")
  }
  hubs <- do.call(rbind, hub_list); rownames(hubs) <- NULL
  write.csv(hubs, file.path(OUT_DIR, "hub_genes",
                            paste0("mirna_hubs_", tag, "_top", N_HUBS, ".csv")),
            row.names = FALSE)
  cat("miRNAs in more than one", tag, "module:",
      sum(duplicated(hubs$miRNA)), "(should be 0)\n")
  hubs
}

hub_mir_signed   <- extract_hubs(MEs_mir_signed,   colors_mir_signed,   "signed")
hub_mir_unsigned <- extract_hubs(MEs_mir_unsigned, colors_mir_unsigned, "unsigned")


# guilt by association
# Positive tail: mRNAs rising with the module (host genes, shared
#                transcriptional control, shared cell population).
# Negative tail: mRNAs falling as the module rises, i.e. candidate
#                targets. For miRNAs this is the more informative tail.
# These are correlations, not validated targets; label them as such.

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr)

if (!file.exists(MRNA_VST_RDS)) {
  cat("\nmRNA VST not found at", MRNA_VST_RDS, "\nSkipping guilt-by-association.\n")
} else {
  mrna_vst <- readRDS(MRNA_VST_RDS)             # genes x samples
  shared   <- intersect(colnames(mrna_vst), rownames(datExpr_mir))
  cat("\nSamples shared with the mRNA matrix:", length(shared), "\n")
  stopifnot(length(shared) > 100)
  
  # align by barcode: the two files store samples in different row orders
  mrna_al  <- t(mrna_vst[, shared])             # samples x genes
  mes_al   <- MEs_mir_signed[shared, , drop = FALSE]
  universe <- gsub("\\..*", "", colnames(mrna_al))   # strip Ensembl versions
  
  gba_cor <- cor(mes_al, mrna_al, use = "pairwise.complete.obs")   # modules x genes
  
  dir.create(file.path(OUT_DIR, "enrich", "GBA_positive"), showWarnings = FALSE)
  dir.create(file.path(OUT_DIR, "enrich", "GBA_negative"), showWarnings = FALSE)
  
  run_tail <- function(ids, mod, tail) {
    out_dir <- file.path(OUT_DIR, "enrich", paste0("GBA_", tail))
    plots <- list()
    for (ont in c("BP", "CC", "MF")) {
      res <- tryCatch(
        enrichGO(gene = gsub("\\..*", "", ids), universe = universe,
                 OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = ont,
                 pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05),
        error = function(e) { cat("   ", ont, "failed:", e$message, "\n"); NULL })
      if (!is.null(res) && nrow(as.data.frame(res)) > 0) {
        write.csv(as.data.frame(res),
                  file.path(out_dir, paste0("GO_", ont, "_", mod, ".csv")), row.names = TRUE)
        plots[[ont]] <- dotplot(res, showCategory = 10, font.size = 9, label_format = 60) +
          theme_minimal() + ggtitle(paste0("GO ", ont, " (miRNA ", mod, ", ", tail, " partners)"))
      }
    }
    if (length(plots) > 0) {
      ggsave(file.path(out_dir, paste0("GO_combined_", mod, ".png")),
             ggarrange(plotlist = plots, ncol = 1, nrow = length(plots)),
             width = 10, height = 5 * length(plots), dpi = 300)
    } else cat("    no significant terms:", mod, tail, "\n")
  }
  
  partner_rows <- list()
  for (mod in rownames(gba_cor)) {
    r   <- gba_cor[mod, ]
    pos <- names(sort(r, decreasing = TRUE))[1:GBA_TOP_GENES]
    neg <- names(sort(r, decreasing = FALSE))[1:GBA_TOP_GENES]
    cat("Module", mod, "| positive tail r", round(r[pos[GBA_TOP_GENES]], 3), "to", round(r[pos[1]], 3),
        "| negative tail r", round(r[neg[1]], 3), "to", round(r[neg[GBA_TOP_GENES]], 3), "\n")
    
    sym <- function(ids) {
      s <- mapIds(org.Hs.eg.db, keys = gsub("\\..*", "", ids), column = "SYMBOL",
                  keytype = "ENSEMBL", multiVals = "first")
      ifelse(is.na(s), ids, s)
    }
    partner_rows[[mod]] <- rbind(
      data.frame(Module = mod, Tail = "positive", EnsemblID = pos, Symbol = sym(pos), r = round(r[pos], 4)),
      data.frame(Module = mod, Tail = "negative", EnsemblID = neg, Symbol = sym(neg), r = round(r[neg], 4)))
    
    run_tail(pos, mod, "positive")
    run_tail(neg, mod, "negative")
  }
  partners <- do.call(rbind, partner_rows); rownames(partners) <- NULL
  write.csv(partners, file.path(OUT_DIR, "tables", "mirna_mrna_partners_signed.csv"), row.names = FALSE)
  
  
# mirna vs mrna modules
  # Strong negative cells are the interesting ones: a miRNA programme
  # that rises exactly where an mRNA programme falls.
  
  if (file.exists(MRNA_ME_RDS)) {
    mrna_MEs <- readRDS(MRNA_ME_RDS)
    both     <- intersect(rownames(mrna_MEs), rownames(MEs_mir_signed))
    xc <- cor(MEs_mir_signed[both, , drop = FALSE], mrna_MEs[both, , drop = FALSE])
    xp <- corPvalueStudent(xc, length(both))
    tm <- paste0(signif(xc, 2), "\n(", signif(xp, 1), ")"); dim(tm) <- dim(xc)
    
    png(file.path(OUT_DIR, "figures", "mirna_vs_mrna_module_correlation.png"),
        width = 1800, height = 1200, res = 150)
    par(mar = c(7, 9, 3, 3))
    labeledHeatmap(Matrix = xc, xLabels = paste0("mRNA-", colnames(xc)),
                   yLabels = paste0("miRNA-", rownames(xc)),
                   colorLabels = FALSE, colors = blueWhiteRed(50),
                   textMatrix = tm, setStdMargins = FALSE, cex.text = 0.55,
                   zlim = c(-1, 1), main = "miRNA modules vs mRNA modules (signed eigengenes)")
    dev.off()
    write.csv(cbind(miRNA_Module = rownames(xc), round(as.data.frame(xc), 4)),
              file.path(OUT_DIR, "tables", "mirna_vs_mrna_module_correlation.csv"), row.names = FALSE)
  }
}


# feature export
# Eigengenes as the per-patient feature table. Named mircoe_ because the
# tag "mir" is already assigned to miRNA expression values; confirm the
# tag with the team before submitting.

stopifnot(!any(is.na(MEs_mir_signed)))
stopifnot(all(nchar(rownames(MEs_mir_signed)) == 16))
write.csv(MEs_mir_signed, file.path(OUT_DIR, "tables", "mircoe_features.csv"), row.names = TRUE)


# save session
cor <- stats::cor

save(datExpr_mir, subtype_mir,
     power_mir_signed, power_mir_unsigned,
     netwk_mir_signed, netwk_mir_unsigned,
     colors_mir_signed, colors_mir_unsigned,
     MEs_mir_signed, MEs_mir_unsigned,
     mt_mir_signed, mt_mir_unsigned,
     hub_mir_signed, hub_mir_unsigned,
     file = file.path(OUT_DIR, "R_data_miRNA", "mirna_wgcna_session.RData"))

cat("\nmiRNA WGCNA pipeline complete. Outputs in:", OUT_DIR, "\n")
sessionInfo()