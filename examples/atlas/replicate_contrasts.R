# Compare anonymous labels by paired replicate-level count contrasts.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/replicate_contrasts.R
# Requires: edgeR.

set.seed(1729)
out <- "atlas_replicate_contrasts"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages(library(edgeR))
# Abstract post-aggregation example. The inputs are counts by independent unit
# and anonymous label, with no sequence data or design of perturbations.
meta <- expand.grid(unit=factor(1:12),label=factor(c("A","B")))
design <- model.matrix(~unit+label,meta)
offset <- matrix(rnorm(120*12,sd=.45),120)
eta <- 4 + offset[,meta$unit] + outer(as.numeric(1:120<=12),as.numeric(meta$label=="B"))
counts <- matrix(rnbinom(length(eta),mu=exp(eta),size=15),120)
colnames(counts) <- paste0("S",1:ncol(counts))
save_table(data.frame(feature=1:120,counts),"aggregates")
save_table(data.frame(sample=colnames(counts),meta),"labels")
y <- calcNormFactors(DGEList(counts))
fit <- glmQLFit(estimateDisp(y,design),design)
tab <- topTags(glmQLFTest(fit,coef="labelB"),n=Inf,sort.by="none")$table
stopifnot(nrow(tab)==120,median(tab$logFC[1:12])>0)
save_table(data.frame(feature=1:120,tab),"paired_effects")
print(head(tab))

