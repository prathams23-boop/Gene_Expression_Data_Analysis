
# WGCNA pipeline for TCGA-BRCA miRNA expression data
# Input: raw counts (miRNA_filter1v2.xlsx), 271 miRNAs x 963 tumour samples
# Normalisation: DESeq2 size factors + VST, the same path used for mRNA and
# lncRNA. PAM50 subtype is the sample trait.


library(readxl)
library(DESeq2)
library(WGCNA)
library(matrixStats)
library(gplots)
library(ggplot2)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()


BASE <- "/Users/PrathamShah/Desktop/IIITH/Codes/WGCNA_Pipeline/Gene_Expression_Data_Analysis"

MIRNA_RAW_XLSX <- file.path(BASE, "miRNA_filter1v2.xlsx")

# the raw file has no Subtype column, so labels are read from the normalised
# file supplied earlier and matched by barcode
SUBTYPE_XLSX <- file.path(BASE, "DEmiRs_271_TvsN_subtype_common_samples_normalized.xlsx")
SUBTYPE_COL  <- "Subtypes"

OUT_DIR <- file.path(BASE, "miRNA WGCNA")

# outputs of the mRNA pipeline, used by the guilt-by-association section
MRNA_VST_RDS <- file.path(BASE, "mRNA WGCNA", "R_data_mrna_2", "mrna_vst_all_expressed.rds")
MRNA_ME_RDS  <- file.path(BASE, "mRNA WGCNA", "R_data_mrna_2", "mrna_MEs_signed.rds")

R2_TARGET  <- 0.80   # scale-free fit target
MIN_MEAN_K <- 5      # mean connectivity floor

MIN_MODULE_SIZE <- 10
DEEP_SPLIT      <- 2
MERGE_CUT       <- 0.25
MAX_BLOCK_SIZE  <- 12000

N_HUBS        <- 10
GBA_TOP_GENES <- 200   # mRNAs taken from each tail for GO enrichment

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
for (sub in c("figures", "tables", "enrich", "hub_genes", "R_data_miRNA")) {
  dir.create(file.path(OUT_DIR, sub), showWarnings = FALSE)
}


# summary collector
SUMMARY <- list()
add_sum <- function(section, network, item, metric, value) {
  SUMMARY[[length(SUMMARY) + 1L]] <<- data.frame(
    Section = section, Network = network, Item = item,
    Metric = metric, Value = as.character(value), stringsAsFactors = FALSE)
  invisible(NULL)
}

add_sum("run", "-", "date", "value", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
add_sum("run", "-", "input", "file", basename(MIRNA_RAW_XLSX))
add_sum("run", "-", "normalisation", "method", "DESeq2 size factors + VST")
add_sum("run", "-", "settings", "R2_TARGET", R2_TARGET)
add_sum("run", "-", "settings", "MIN_MEAN_K", MIN_MEAN_K)
add_sum("run", "-", "settings", "MIN_MODULE_SIZE", MIN_MODULE_SIZE)
add_sum("run", "-", "settings", "DEEP_SPLIT", DEEP_SPLIT)
add_sum("run", "-", "settings", "MERGE_CUT", MERGE_CUT)



# 1. read raw counts


raw_tbl <- as.data.frame(read_excel(MIRNA_RAW_XLSX, sheet = 1))
rownames(raw_tbl) <- raw_tbl[[1]]
raw_tbl[[1]] <- NULL

counts_mir <- as.matrix(raw_tbl)
mode(counts_mir) <- "numeric"

# read_excel can turn barcode hyphens into dots; undo that
if (!any(grepl("-", colnames(counts_mir)))) {
  colnames(counts_mir) <- gsub("\\.", "-", colnames(counts_mir))
}

cat("Count matrix (miRNAs x samples):", dim(counts_mir), "\n")
stopifnot(!any(duplicated(rownames(counts_mir))), !any(duplicated(colnames(counts_mir))))
if (!all(nchar(colnames(counts_mir)) %in% c(15, 16))) {
  stop("Column names do not look like TCGA barcodes. Check the file orientation.")
}

add_sum("cohort", "-", "miRNAs", "n", nrow(counts_mir))
add_sum("cohort", "-", "samples", "n", ncol(counts_mir))

# subtype labels

sub_tbl <- as.data.frame(read_excel(SUBTYPE_XLSX, sheet = 1))
rownames(sub_tbl) <- sub_tbl[[1]]
stopifnot(SUBTYPE_COL %in% colnames(sub_tbl))

subtype_all <- sub_tbl[[SUBTYPE_COL]]
names(subtype_all) <- rownames(sub_tbl)
subtype_all[subtype_all == "TNBC"] <- "Basal"   # cosmetic rename, as elsewhere

missing_lab <- setdiff(colnames(counts_mir), names(subtype_all))
if (length(missing_lab) > 0) {
  stop("No subtype label for ", length(missing_lab), " samples, e.g. ",
       paste(head(missing_lab, 3), collapse = ", "))
}
subtype_mir <- subtype_all[colnames(counts_mir)]
cat("\nSubtype composition:\n"); print(table(subtype_mir))
for (s in names(table(subtype_mir))) {
  add_sum("cohort", "-", paste0("subtype_", s), "n", as.integer(table(subtype_mir)[s]))
}



lib_size <- colSums(counts_mir)
cat("\nNA:", sum(is.na(counts_mir)),
    "| negative:", sum(counts_mir < 0),
    "| zero fraction:", round(mean(counts_mir == 0), 4),
    "| non-integer fraction:", round(mean(abs(counts_mir - round(counts_mir)) > 1e-6), 4), "\n")
cat("Library totals: min", format(min(lib_size), big.mark = ","),
    "| median", format(median(lib_size), big.mark = ","),
    "| max", format(max(lib_size), big.mark = ","), "\n")
stopifnot(mean(abs(counts_mir - round(counts_mir)) > 1e-6) == 0)   # must be raw counts

add_sum("input_check", "-", "zero_fraction", "value", round(mean(counts_mir == 0), 4))
add_sum("input_check", "-", "library_total", "min", min(lib_size))
add_sum("input_check", "-", "library_total", "median", median(lib_size))
add_sum("input_check", "-", "library_total", "max", max(lib_size))



# 4. DESeq2 normalisation and VST
# Intercept-only design: DESeq2 is used purely as a normalisation and
# variance-stabilisation tool, blind to the subtype labels.
# Size factors are estimated from the miRNA counts themselves

counts_int <- counts_mir
storage.mode(counts_int) <- "integer"

dds <- DESeqDataSetFromMatrix(
  countData = counts_int,
  colData   = data.frame(row.names = colnames(counts_mir), subtype = factor(subtype_mir)),
  design    = ~ 1)

dds <- estimateSizeFactors(dds)
sf  <- sizeFactors(dds)

cat("\nSize factors: min", round(min(sf), 4),
    "| median", round(median(sf), 4),
    "| max", round(max(sf), 4),
    "| cor with library total", round(cor(sf, lib_size), 3), "\n")

add_sum("size_factors", "-", "size_factor", "min", round(min(sf), 4))
add_sum("size_factors", "-", "size_factor", "median", round(median(sf), 4))
add_sum("size_factors", "-", "size_factor", "max", round(max(sf), 4))
add_sum("size_factors", "-", "size_factor", "cor_with_library_total", round(cor(sf, lib_size), 3))

# with only 271 features the parametric dispersion fit can fail, so fall back
vst_fit_used <- NA_character_
vsd <- NULL
for (ft in c("parametric", "local", "mean")) {
  vsd <- tryCatch(varianceStabilizingTransformation(dds, blind = TRUE, fitType = ft),
                  error = function(e) { cat("VST fitType", ft, "failed:", e$message, "\n"); NULL })
  if (!is.null(vsd)) { vst_fit_used <- ft; break }
}
if (is.null(vsd)) {
  vsd <- normTransform(dds)
  vst_fit_used <- "normTransform (log2 of normalised counts)"
}
cat("VST fitType used:", vst_fit_used, "\n")

vst_mir <- assay(vsd)                     # miRNAs x samples
cat("VST range:", round(min(vst_mir), 3), "to", round(max(vst_mir), 3), "\n")
cat("cor(mean, sd) after VST:", round(cor(rowMeans(vst_mir), rowSds(vst_mir)), 3),
    " (near 0 => variance stabilised)\n")

png(file.path(OUT_DIR, "figures", "mirna_mean_variance.png"),
    width = 1600, height = 800, res = 150)
par(mfrow = c(1, 2))
plot(log10(rowMeans(counts_mir) + 1), log10(rowVars(counts_mir) + 1), pch = 19, cex = 0.5,
     xlab = "log10 mean (raw counts)", ylab = "log10 variance", main = "miRNA, raw counts")
plot(rowMeans(vst_mir), rowSds(vst_mir), pch = 19, cex = 0.5,
     xlab = "mean VST", ylab = "SD VST", main = paste0("miRNA, after VST (", vst_fit_used, ")"))
par(mfrow = c(1, 1))
dev.off()

add_sum("vst", "-", "fitType", "used", vst_fit_used)
add_sum("vst", "-", "vst_value", "min", round(min(vst_mir), 3))
add_sum("vst", "-", "vst_value", "max", round(max(vst_mir), 3))
add_sum("vst", "-", "cor_mean_sd_after_vst", "value",
        round(cor(rowMeans(vst_mir), rowSds(vst_mir)), 3))

# quality check

datExpr_mir <- t(vst_mir)      # samples x miRNAs, WGCNA orientation

gsg <- goodSamplesGenes(datExpr_mir, verbose = 3)
if (!gsg$allOK) {
  cat("Removing", sum(!gsg$goodGenes), "miRNAs and", sum(!gsg$goodSamples), "samples\n")
  datExpr_mir <- datExpr_mir[gsg$goodSamples, gsg$goodGenes]
}

sampleTree <- hclust(dist(datExpr_mir), method = "average")
png(file.path(OUT_DIR, "figures", "mirna_sample_clustering.png"),
    width = 2400, height = 900, res = 150)
plot(sampleTree, main = "miRNA sample clustering (outlier detection)",
     sub = "", xlab = "", labels = FALSE, cex.main = 1.4)
dev.off()

subtype_mir <- subtype_mir[rownames(datExpr_mir)]
cat("Final cohort:", nrow(datExpr_mir), "samples,", ncol(datExpr_mir), "miRNAs\n")

add_sum("qc", "-", "goodSamplesGenes", "allOK", gsg$allOK)
add_sum("qc", "-", "final_cohort", "samples", nrow(datExpr_mir))
add_sum("qc", "-", "final_cohort", "miRNAs", ncol(datExpr_mir))



# 6. soft threshold selection
# Lowest power reaching R2_TARGET while keeping mean connectivity at or above
# MIN_MEAN_K. If none does, the best R2 among powers that still meet the floor.


powers <- c(1:10, seq(12, 20, by = 2))

sft_signed   <- pickSoftThreshold(datExpr_mir, powerVector = powers,
                                  networkType = "signed",   verbose = 5)
sft_unsigned <- pickSoftThreshold(datExpr_mir, powerVector = powers,
                                  networkType = "unsigned", verbose = 5)

write.csv(sft_signed$fitIndices,
          file.path(OUT_DIR, "tables", "mirna_sft_signed.csv"), row.names = FALSE)
write.csv(sft_unsigned$fitIndices,
          file.path(OUT_DIR, "tables", "mirna_sft_unsigned.csv"), row.names = FALSE)

png(file.path(OUT_DIR, "figures", "mirna_soft_threshold.png"),
    width = 2000, height = 1600, res = 160)
par(mfrow = c(2, 2))
for (s in list(list(sft_unsigned, "Unsigned"), list(sft_signed, "Signed"))) {
  fi <- s[[1]]$fitIndices; r2 <- -sign(fi[, 3]) * fi[, 2]
  plot(fi[, 1], r2, type = "n", xlab = "Soft Threshold (power)",
       ylab = "Scale Free Topology Model Fit, signed R^2",
       main = paste0("Scale independence (miRNA, ", s[[2]], ")"))
  text(fi[, 1], r2, labels = fi[, 1], cex = 0.9, col = "red")
  abline(h = 0.90, col = "red", lty = 2); abline(h = R2_TARGET, col = "blue", lty = 3)
}
for (s in list(list(sft_unsigned, "Unsigned"), list(sft_signed, "Signed"))) {
  fi <- s[[1]]$fitIndices
  plot(fi[, 1], fi[, 5], type = "n", xlab = "Soft Threshold (power)",
       ylab = "Mean Connectivity", main = paste0("Mean connectivity (miRNA, ", s[[2]], ")"))
  text(fi[, 1], fi[, 5], labels = fi[, 1], cex = 0.9, col = "red")
  abline(h = MIN_MEAN_K, col = "grey40", lty = 2)
}
par(mfrow = c(1, 1))
dev.off()

pick_power <- function(sft, tag) {
  fi <- sft$fitIndices
  r2 <- -sign(fi[, 3]) * fi[, 2]
  k  <- fi[, 5]
  add_sum("power", tag, "scale_free_fit", "max_R2", round(max(r2), 3))
  
  both <- which(r2 >= R2_TARGET & k >= MIN_MEAN_K)
  if (length(both) > 0) {
    i <- min(both); branch <- "R2 target met"
  } else {
    ek <- which(k >= MIN_MEAN_K)
    if (length(ek) == 0) {
      i <- 1; branch <- "no power meets the connectivity floor, using power 1"
    } else {
      i <- ek[which.max(r2[ek])]; branch <- "compromise, R2 target not met"
    }
  }
  cat(" ", tag, ":", branch, "| power", fi[i, 1],
      "| R^2", round(r2[i], 3), "| mean k", round(k[i], 2), "\n")
  add_sum("power", tag, "selection", "branch", branch)
  add_sum("power", tag, "selection", "chosen_power", fi[i, 1])
  add_sum("power", tag, "selection", "R2_at_chosen", round(r2[i], 3))
  add_sum("power", tag, "selection", "mean_k_at_chosen", round(k[i], 2))
  fi[i, 1]
}

power_signed   <- pick_power(sft_signed,   "signed")
power_unsigned <- pick_power(sft_unsigned, "unsigned")

# manual override after inspecting the plots
# power_signed   <- 6
# power_unsigned <- 3


# network construction

cor <- WGCNA::cor

build_net <- function(power, type, tag) {
  blockwiseModules(
    datExpr_mir,
    power           = power,
    networkType     = type,
    TOMType         = type,
    deepSplit       = DEEP_SPLIT,
    minModuleSize   = MIN_MODULE_SIZE,
    mergeCutHeight  = MERGE_CUT,
    maxBlockSize    = MAX_BLOCK_SIZE,
    numericLabels   = TRUE,
    saveTOMs        = TRUE,
    saveTOMFileBase = file.path(OUT_DIR, "R_data_miRNA", paste0("mirna_", tag, "_TOM")),
    verbose         = 3)
}

netwk_signed   <- build_net(power_signed,   "signed",   "signed")
netwk_unsigned <- build_net(power_unsigned, "unsigned", "unsigned")

colors_signed   <- labels2colors(netwk_signed$colors)
colors_unsigned <- labels2colors(netwk_unsigned$colors)
names(colors_signed)   <- colnames(datExpr_mir)
names(colors_unsigned) <- colnames(datExpr_mir)

cat("\nSigned module sizes:\n");   print(table(colors_signed))
cat("Unsigned module sizes:\n");   print(table(colors_unsigned))

write.csv(as.data.frame(table(colors_signed)),
          file.path(OUT_DIR, "tables", "mirna_module_sizes_signed.csv"), row.names = FALSE)
write.csv(as.data.frame(table(colors_unsigned)),
          file.path(OUT_DIR, "tables", "mirna_module_sizes_unsigned.csv"), row.names = FALSE)
write.csv(data.frame(miRNA = colnames(datExpr_mir),
                     ModuleSigned = colors_signed,
                     ModuleUnsigned = colors_unsigned),
          file.path(OUT_DIR, "tables", "mirna_module_assignment.csv"), row.names = FALSE)

for (tag in c("signed", "unsigned")) {
  cv <- if (tag == "signed") colors_signed else colors_unsigned
  tb <- table(cv)
  add_sum("modules", tag, "modules_excluding_grey", "n", sum(names(tb) != "grey"))
  add_sum("modules", tag, "grey", "fraction", round(mean(cv == "grey"), 3))
  for (m in names(tb)) add_sum("modules", tag, paste0("module_", m), "size", as.integer(tb[m]))
}

# dendrograms. With 271 leaves the miRNA names stay readable, so they are drawn.
draw_dendro <- function(netwk, colors_vec, label, power, file) {
  png(file, width = 3000, height = 1400, res = 160)
  plotDendroAndColors(
    netwk$dendrograms[[1]], colors_vec[netwk$blockGenes[[1]]], "Module colours",
    main = paste0("miRNA Network - ", label, " (power ", power, ")"),
    dendroLabels = colnames(datExpr_mir)[netwk$blockGenes[[1]]],
    cex.dendroLabels = 0.35, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  dev.off()
}
draw_dendro(netwk_signed, colors_signed, "SIGNED", power_signed,
            file.path(OUT_DIR, "figures", "mirna_dendrogram_signed.png"))
draw_dendro(netwk_unsigned, colors_unsigned, "UNSIGNED", power_unsigned,
            file.path(OUT_DIR, "figures", "mirna_dendrogram_unsigned.png"))


# module eigengenes

get_MEs <- function(colors_vec, tag) {
  obj <- moduleEigengenes(datExpr_mir, colors = colors_vec)
  pv  <- as.numeric(obj$varExplained[1, ])
  names(pv) <- gsub("^ME", "", colnames(obj$eigengenes))
  for (m in names(pv)) {
    if (m != "grey") add_sum("modules", tag, paste0("module_", m),
                             "var_explained_by_ME", round(pv[[m]], 4))
  }
  MEs <- obj$eigengenes
  MEs <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]
  MEs <- orderMEs(MEs)
  colnames(MEs) <- gsub("^ME", "", colnames(MEs))
  MEs
}
MEs_signed   <- get_MEs(colors_signed,   "signed")
MEs_unsigned <- get_MEs(colors_unsigned, "unsigned")

draw_me_heatmap <- function(MEs, label, file) {
  if (ncol(MEs) < 2) { cat("Fewer than 2 modules in", label, "; skipping heatmap\n"); return(invisible()) }
  png(file, width = 1400, height = 1200, res = 150)
  heatmap.2(cor(MEs), main = paste0("miRNA Module Correlation\n(", label, ")"),
            trace = "none", col = colorRampPalette(c("blue", "white", "red"))(50),
            key = TRUE, key.title = "Correlation", key.xlab = "Value",
            density.info = "none", denscol = NA)
  dev.off()
}
draw_me_heatmap(MEs_signed,   "SIGNED",   file.path(OUT_DIR, "figures", "mirna_heatmap_signed.png"))
draw_me_heatmap(MEs_unsigned, "UNSIGNED", file.path(OUT_DIR, "figures", "mirna_heatmap_unsigned.png"))



# 9. module to subtype relationships
# PAM50 is four-level categorical, so it is one-hot encoded and each eigengene
# is correlated against each indicator column. Against a 0/1 column this is
# algebraically a scaled difference of group means, which is why the summary
# also reports the gap in SD units and the variance explained.


subtype_factor <- factor(subtype_mir[rownames(datExpr_mir)])
trait_mat <- model.matrix(~ 0 + subtype_factor)
colnames(trait_mat) <- levels(subtype_factor)
rownames(trait_mat) <- rownames(datExpr_mir)

module_trait <- function(MEs, tag) {
  mtCor <- cor(MEs, trait_mat, use = "pairwise.complete.obs")
  mtP   <- corPvalueStudent(mtCor, nrow(MEs))
  txt   <- paste0(signif(mtCor, 2), "\n(", signif(mtP, 1), ")"); dim(txt) <- dim(mtCor)
  
  png(file.path(OUT_DIR, "figures", paste0("mirna_module_trait_", tag, ".png")),
      width = 1600, height = 1400, res = 150)
  par(mar = c(6, 9, 3, 3))
  labeledHeatmap(Matrix = mtCor, xLabels = colnames(trait_mat),
                 yLabels = paste0("ME", rownames(mtCor)), ySymbols = rownames(mtCor),
                 colorLabels = FALSE, colors = blueWhiteRed(50),
                 textMatrix = txt, setStdMargins = FALSE, cex.text = 0.7, zlim = c(-1, 1),
                 main = paste0("Module-Subtype Relationships (miRNA, ", tag, ")"))
  dev.off()
  
  out  <- as.data.frame(mtCor); colnames(out)  <- paste0("cor_", colnames(out))
  outP <- as.data.frame(mtP);   colnames(outP) <- paste0("p_",   colnames(outP))
  res  <- cbind(Module = rownames(mtCor), out, outP)
  write.csv(res, file.path(OUT_DIR, "tables", paste0("mirna_module_trait_", tag, ".csv")),
            row.names = FALSE)
  
  p_sub <- colMeans(trait_mat)
  for (m in rownames(mtCor)) {
    for (s in colnames(mtCor)) {
      r <- mtCor[m, s]
      add_sum("module_trait", tag, paste0(m, " vs ", s), "r", round(r, 4))
      add_sum("module_trait", tag, paste0(m, " vs ", s), "p", signif(mtP[m, s], 3))
      add_sum("module_trait", tag, paste0(m, " vs ", s), "r2_var_explained", round(r^2, 4))
      add_sum("module_trait", tag, paste0(m, " vs ", s), "mean_gap_in_SD",
              round(r / sqrt(p_sub[[s]] * (1 - p_sub[[s]])), 3))
    }
    j <- which.max(abs(mtCor[m, ]))
    add_sum("module_trait_top", tag, paste0("module_", m), "strongest_subtype", colnames(mtCor)[j])
    add_sum("module_trait_top", tag, paste0("module_", m), "strongest_r", round(mtCor[m, j], 4))
  }
  res
}

mt_signed   <- module_trait(MEs_signed,   "signed")
mt_unsigned <- module_trait(MEs_unsigned, "unsigned")
print(mt_signed)


# module membership and hub mirnas

extract_hubs <- function(MEs, colors_vec, tag) {
  MM <- as.data.frame(cor(datExpr_mir, MEs, use = "pairwise.complete.obs"))
  write.csv(cbind(miRNA = rownames(MM), Module = colors_vec[rownames(MM)], round(MM, 4)),
            file.path(OUT_DIR, "tables", paste0("mirna_module_membership_", tag, ".csv")),
            row.names = FALSE)
  
  hub_list <- list()
  for (mod in colnames(MM)) {
    members <- names(colors_vec)[colors_vec == mod]
    kme <- setNames(MM[members, mod], members)
    top <- sort(kme, decreasing = TRUE)[1:min(N_HUBS, length(kme))]
    hub_list[[mod]] <- data.frame(Module = mod, miRNA = names(top),
                                  kME = round(as.numeric(top), 4))
    cat("  Module", mod, "(", length(members), "miRNAs ) top hub:",
        names(top)[1], "(kME =", round(top[1], 3), ")\n")
    add_sum("hubs", tag, paste0("module_", mod), "top_hub", names(top)[1])
    add_sum("hubs", tag, paste0("module_", mod), "top_hub_kME", round(as.numeric(top[1]), 4))
    add_sum("hubs", tag, paste0("module_", mod), "hub_list", paste(names(top), collapse = "; "))
  }
  hubs <- do.call(rbind, hub_list); rownames(hubs) <- NULL
  write.csv(hubs, file.path(OUT_DIR, "hub_genes",
                            paste0("mirna_hubs_", tag, "_top", N_HUBS, ".csv")), row.names = FALSE)
  hubs
}

hub_signed   <- extract_hubs(MEs_signed,   colors_signed,   "signed")
hub_unsigned <- extract_hubs(MEs_unsigned, colors_unsigned, "unsigned")


# 11. guilt by association against the mRNA matrix
# GO does not properly annotate miRNAs, so each miRNA module eigengene is correlated
# against every mRNA and the two tails are annotated instead.
#   Positive tail: mRNAs rising with the module (host genes, shared
#                  transcriptional control, shared cell population).
#   Negative tail: mRNAs falling as the module rises, i.e. candidate targets.
#                  For miRNAs this is the more informative tail.
# These are correlations, not validated targets.


library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr)

if (!file.exists(MRNA_VST_RDS)) {
  cat("\nmRNA VST not found at", MRNA_VST_RDS, "\nSkipping guilt-by-association.\n")
  add_sum("gba", "signed", "status", "value", "skipped, mRNA VST not found")
} else {
  mrna_vst <- readRDS(MRNA_VST_RDS)                  # genes x samples
  shared   <- intersect(colnames(mrna_vst), rownames(datExpr_mir))
  cat("\nSamples shared with the mRNA matrix:", length(shared), "\n")
  stopifnot(length(shared) > 100)
  add_sum("gba", "signed", "samples_shared_with_mRNA", "n", length(shared))
  
  # align by barcode: the two files store samples in different orders
  mrna_al  <- t(mrna_vst[, shared])                  # samples x genes
  mes_al   <- MEs_signed[shared, , drop = FALSE]
  universe <- gsub("\\..*", "", colnames(mrna_al))   # strip Ensembl versions
  
  gba_cor <- cor(mes_al, mrna_al, use = "pairwise.complete.obs")   # modules x genes
  
  dir.create(file.path(OUT_DIR, "enrich", "GBA_positive"), showWarnings = FALSE)
  dir.create(file.path(OUT_DIR, "enrich", "GBA_negative"), showWarnings = FALSE)
  
  run_tail <- function(ids, mod, tail) {
    out_dir <- file.path(OUT_DIR, "enrich", paste0("GBA_", tail))
    plots   <- list()
    n_terms <- c(BP = 0L, CC = 0L, MF = 0L)
    top_bp  <- NA_character_
    for (ont in c("BP", "CC", "MF")) {
      res <- tryCatch(
        enrichGO(gene = gsub("\\..*", "", ids), universe = universe,
                 OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = ont,
                 pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05),
        error = function(e) { cat("   ", ont, "failed:", e$message, "\n"); NULL })
      if (!is.null(res) && nrow(as.data.frame(res)) > 0) {
        rdf <- as.data.frame(res)
        n_terms[[ont]] <- nrow(rdf)
        if (ont == "BP") top_bp <- rdf$Description[1]
        write.csv(rdf, file.path(out_dir, paste0("GO_", ont, "_", mod, ".csv")), row.names = TRUE)
        plots[[ont]] <- dotplot(res, showCategory = 10, font.size = 9, label_format = 60) +
          theme_minimal() + ggtitle(paste0("GO ", ont, " (miRNA ", mod, ", ", tail, " partners)"))
      }
    }
    if (length(plots) > 0) {
      # the tail is in the file name, so the positive and negative sets do not
      # collide when the figures are collected into one folder
      ggsave(file.path(out_dir, paste0("GBA_", tail, "_", mod, ".png")),
             ggarrange(plotlist = plots, ncol = 1, nrow = length(plots)),
             width = 10, height = 5 * length(plots), dpi = 300)
    } else cat("    no significant terms:", mod, tail, "\n")
    
    for (ont in c("BP", "CC", "MF")) {
      add_sum("gba", "signed", paste0(mod, " / ", tail),
              paste0("n_significant_GO_", ont), n_terms[[ont]])
    }
    add_sum("gba", "signed", paste0(mod, " / ", tail), "top_GO_BP_term", top_bp)
  }
  
  partner_rows <- list()
  for (mod in rownames(gba_cor)) {
    r   <- gba_cor[mod, ]
    pos <- names(sort(r, decreasing = TRUE))[1:GBA_TOP_GENES]
    neg <- names(sort(r, decreasing = FALSE))[1:GBA_TOP_GENES]
    cat("Module", mod,
        "| positive tail r", round(r[pos[GBA_TOP_GENES]], 3), "to", round(r[pos[1]], 3),
        "| negative tail r", round(r[neg[1]], 3), "to", round(r[neg[GBA_TOP_GENES]], 3), "\n")
    add_sum("gba", "signed", paste0(mod, " / positive"), "r_range",
            paste0(round(r[pos[GBA_TOP_GENES]], 3), " to ", round(r[pos[1]], 3)))
    add_sum("gba", "signed", paste0(mod, " / negative"), "r_range",
            paste0(round(r[neg[1]], 3), " to ", round(r[neg[GBA_TOP_GENES]], 3)))
    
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
  write.csv(partners, file.path(OUT_DIR, "tables", "mirna_mrna_partners_signed.csv"),
            row.names = FALSE)
  
  # --- miRNA modules against mRNA modules ------------------------------------
  # Strong negative cells are the interesting ones: a miRNA programme that
  # rises exactly where an mRNA programme falls.
  
  if (file.exists(MRNA_ME_RDS)) {
    mrna_MEs <- readRDS(MRNA_ME_RDS)
    both <- intersect(rownames(mrna_MEs), rownames(MEs_signed))
    xc <- cor(MEs_signed[both, , drop = FALSE], mrna_MEs[both, , drop = FALSE])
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
              file.path(OUT_DIR, "tables", "mirna_vs_mrna_module_correlation.csv"),
              row.names = FALSE)
    
    for (m in rownames(xc)) {
      jmin <- which.min(xc[m, ]); jmax <- which.max(xc[m, ])
      add_sum("cross_modality", "signed", paste0("miRNA_", m), "strongest_negative_mRNA_module",
              paste0(colnames(xc)[jmin], " (r = ", round(xc[m, jmin], 3), ")"))
      add_sum("cross_modality", "signed", paste0("miRNA_", m), "strongest_positive_mRNA_module",
              paste0(colnames(xc)[jmax], " (r = ", round(xc[m, jmax], 3), ")"))
    }
  } else {
    cat("mRNA eigengenes not found; skipping the cross-modality map.\n")
    add_sum("cross_modality", "signed", "status", "value", "skipped, mRNA eigengenes not found")
  }
}



# 12. feature export
# Eigengenes as the per-patient feature table for the downstream classifier.
# Named mircoe_


stopifnot(!any(is.na(MEs_signed)))
write.csv(MEs_signed, file.path(OUT_DIR, "tables", "mircoe_features.csv"), row.names = TRUE)
add_sum("export", "signed", "mircoe_features.csv", "dimensions",
        paste(nrow(MEs_signed), "x", ncol(MEs_signed)))


# summary

summary_df <- do.call(rbind, SUMMARY)
rownames(summary_df) <- NULL
summary_path <- file.path(OUT_DIR, "mirna_summary.csv")
write.csv(summary_df, summary_path, row.names = FALSE)

cat("\nSummary written to:", summary_path,
    "|", nrow(summary_df), "rows |",
    paste(unique(summary_df$Section), collapse = ", "), "\n")


# saving

cor <- stats::cor

save(datExpr_mir, subtype_mir, sf, vst_fit_used,
     power_signed, power_unsigned,
     netwk_signed, netwk_unsigned,
     colors_signed, colors_unsigned,
     MEs_signed, MEs_unsigned,
     mt_signed, mt_unsigned,
     hub_signed, hub_unsigned,
     summary_df,
     file = file.path(OUT_DIR, "R_data_miRNA", "mirna_wgcna_session.RData"))

cat("\nmiRNA WGCNA complete. Outputs in:", OUT_DIR, "\n")

