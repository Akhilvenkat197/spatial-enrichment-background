# Revision step 6: clusterProfiler::enricher() itself on the 49 cell-level lists, with its
# default universe and with the panel as universe.  Rscript rev6_clusterprofiler.R <lists.csv> <t2g.csv> <out.csv>
if (!exists("ARGS")) ARGS <- commandArgs(TRUE)
suppressPackageStartupMessages(library(clusterProfiler))
l <- read.csv(ARGS[1]); t2g <- read.csv(ARGS[2]); l$de <- l$de %in% c("True", "TRUE", TRUE)
n <- function(...) { r <- suppressMessages(enricher(..., TERM2GENE = t2g)); if (is.null(r)) 0 else sum(r@result$p.adjust < 0.05) }
o <- do.call(rbind, lapply(split(l, l$list_id), function(x) { q <- x$gene[x$de]
  data.frame(list_id = x$list_id[1], default = n(q), panel = n(q, universe = x$gene), default_min5 = n(q, minGSSize = 5), panel_min5 = n(q, universe = x$gene, minGSSize = 5)) }))
write.csv(o, ARGS[3], row.names = FALSE); print(colMeans(o[-1])); print(colSums(o[-1] > 0)); print(sapply(o[-1], max))

