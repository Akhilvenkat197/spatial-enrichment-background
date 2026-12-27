# Revision step 3: differential expression with the MOUSE (or donor) as the unit.
#   Rscript rev3_sample_level_de.R <folder with counts_*.csv> <out.csv>
# Raw counts summed per animal; TMM; edgeR quasi-likelihood F test (robust);
# BH within each list. "adj" = known technical block in the design.
# limma-voom on the same design is reported beside it as a check.
suppressPackageStartupMessages(library(edgeR))
a <- commandArgs(TRUE); dir <- a[1]
rd <- function(i) read.csv(file.path(dir, paste0("counts_", i, ".csv")), check.names = FALSE, colClasses = c(sample = "character", batch = "character"))
agg <- function(d, by) { g <- colnames(d)[-(1:5)]; k <- do.call(paste, c(d[by], sep = "|")); m <- rowsum(as.matrix(d[g]), k); meta <- d[match(rownames(m), k), by, drop = FALSE]; list(y = t(m), meta = meta) }
out <- list()
run <- function(y, X, con, id, ds, design, n1, n2) {
  storage.mode(y) <- "double"; e <- DGEList(y); keep <- filterByExpr(e, X, min.count = 10); e <- calcNormFactors(e[keep, , keep.lib.sizes = FALSE])
  e <- estimateDisp(e, X, robust = TRUE); f <- glmQLFit(e, X, robust = TRUE); r <- glmQLFTest(f, contrast = con)$table
  v <- topTable(eBayes(contrasts.fit(lmFit(voom(e, X), X), con), robust = TRUE), n = Inf, sort.by = "none")
  out[[length(out) + 1]] <<- data.frame(dataset = ds, design = design, list_id = id, gene = rownames(y)[keep], log2FC = r$logFC, pvalue = r$PValue, padj = p.adjust(r$PValue, "BH"),
    voom_p = v$P.Value, voom_padj = v$adj.P.Val, n1 = n1, n2 = n2, resid_df = nrow(X) - ncol(X), n_panel = nrow(y))
}
two <- function(y, g, ref, alt, id, ds, block = NULL, design = "plain") {
  g <- factor(g, levels = c(ref, alt)); X <- if (is.null(block)) model.matrix(~g) else model.matrix(~ factor(block) + g)
  run(y, X, as.numeric(colnames(X) == paste0("g", alt)), id, ds, design, sum(g == alt), sum(g == ref))
}
# 01: 19 sections from 15 mice. Sections 1 and 2 of a genotype come from one mouse (obs/gen in the h5ad, 15 levels).
d <- rd("01"); d$mouse <- sub("(_|[A-Z])2$", "\\11", d$sample); d$mouse <- ifelse(d$sample == "5xFAD2", "5xFAD1", ifelse(d$sample == "Trem2_2", "Trem2_1", ifelse(d$sample == "Trem2_5xFAD2", "Trem2_5xFAD1", ifelse(d$sample == "WT2", "WT1", d$sample))))
stopifnot(length(unique(d$mouse)) == 15)
d <- d[c("sample", "group", "batch", "cell_type", "n_cells", setdiff(colnames(d), c("sample", "group", "batch", "cell_type", "n_cells", "mouse")), "mouse")]
g01 <- setdiff(colnames(d), c("sample", "group", "batch", "cell_type", "n_cells", "mouse"))
C5 <- list(c("5xFAD", "WT"), c("Trem2", "WT"), c("Trem2_5xFAD", "Trem2"), c("Trem2_5xFAD", "5xFAD"), c("Trem2_5xFAD", "WT"))
for (ct in unique(d$cell_type)) { s <- d[d$cell_type == ct, ]; y <- t(rowsum(as.matrix(s[g01]), s$mouse)); m <- s[match(colnames(y), s$mouse), ]
  G <- factor(m$group, levels = c("WT", "5xFAD", "Trem2", "Trem2_5xFAD"))
  for (ds in c("adj", "plain")) { X <- if (ds == "adj") model.matrix(~ 0 + G + factor(m$batch)) else model.matrix(~ 0 + G)
    for (k in C5) { con <- (colnames(X) == paste0("G", k[1])) - (colnames(X) == paste0("G", k[2])); run(y, X, con, paste0("01__", k[1], "_vs_", k[2], "__", ct), "01", ds, sum(G == k[1]), sum(G == k[2])) } } }
# 03: two mice per slide (GEO), separate tissue pieces; fields of view 1-20 and 41 / 21-40 on slide S10, 1-22 / 23-43 on S18.
d <- rd("03"); f <- as.integer(d$batch); s10 <- grepl("S10", d$sample); d$mouse <- paste0(ifelse(s10, "S10", "S18"), ifelse((s10 & (f <= 20 | f == 41)) | (!s10 & f <= 22), "a", "b")); g <- colnames(d)[6:955]; k <- paste(d$mouse, d$group, sep = "|")
y <- t(rowsum(as.matrix(d[g]), k)); p <- do.call(rbind, strsplit(colnames(y), "|", fixed = TRUE)); print(tapply(d$n_cells, list(d$mouse, d$group), sum))
two(y, p[, 2], "distal", "proximal", "03__proximal_vs_distal", "03", p[, 1], "plain")
# 05
d <- rd("05"); y <- t(as.matrix(d[-(1:5)])); two(y, d$group, "WT", "5xFAD", "05__5xFAD_vs_WT", "05")
# 06 (human)
d <- rd("06"); for (ct in unique(d$cell_type)) { s <- d[d$cell_type == ct, ]; two(t(as.matrix(s[-(1:5)])), s$group, "E3", "E4", paste0("06__E4_vs_E3__", ct), "06") }
# 07b: genotypes from GEO GSE275026
d <- rd("07b"); G <- c("635" = "Control", "663" = "Control", "348" = "5xFAD", "538" = "5xFAD", "662" = "5xFAD"); d <- d[d$sample %in% names(G), ]; y <- t(as.matrix(d[-(1:5)]))
two(y, G[d$sample], "Control", "5xFAD", "07b__5xFAD_vs_Control", "07b"); two(y, G[d$sample], "Control", "5xFAD", "07b__5xFAD_vs_Control", "07b", d$batch, "adj")
# 08: three mice (GEO), five sections; neighbour / non-neighbour paired within mouse (and, as a check, within section)
d <- rd("08"); d$mouse <- substr(d$sample, 1, 4); g <- colnames(d)[6:501]; k <- paste(d$mouse, d$group, sep = "|"); y <- t(rowsum(as.matrix(d[g]), k)); p <- do.call(rbind, strsplit(colnames(y), "|", fixed = TRUE))
two(y, p[, 2], "nonneighbor", "neighbor", "08__Tcell_neighbor_vs_non", "08", p[, 1], "plain"); two(t(as.matrix(d[g])), d$group, "nonneighbor", "neighbor", "08__Tcell_neighbor_vs_non", "08", d$sample, "bysection")
r <- do.call(rbind, out); write.csv(r, a[2], row.names = FALSE)
z <- aggregate(cbind(DE = padj < .05, DE_voom = voom_padj < .05, tested = 1) ~ design + dataset + list_id, r, sum); z$n <- tapply(paste0(r$n1, "v", r$n2), paste(r$design, r$list_id), `[`, 1)[paste(z$design, z$list_id)]; z$df <- tapply(r$resid_df, paste(r$design, r$list_id), `[`, 1)[paste(z$design, z$list_id)]
print(z[order(z$dataset, z$design, -z$DE), ], row.names = FALSE)
