#!/usr/bin/env R

args <- commandArgs(trailingOnly=TRUE)
outdir <- if (length(args) >= 1) args[[1]] else "results/rfam/processed"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
read_tsv <- function(path) read.delim(path, header=TRUE, sep="\t", quote="", comment.char="", check.names=FALSE, stringsAsFactors=FALSE)
summary <- read_tsv(file.path(outdir, "rfam_nonredundant_summary.tsv"))
fam <- read_tsv(file.path(outdir, "rfam_family_assembly_long.tsv"))
metric <- function(name) as.numeric(summary$value[summary$metric == name][1])

trunc_names <- c("Complete", "5' truncated", "3' truncated", "Both ends truncated")
trunc_values <- c(metric("trunc_no"), metric("trunc_5prime"), metric("trunc_3prime"), metric("trunc_both"))
trunc_cols <- c("#2C7FB8", "#FDAE61", "#F46D43", "#D73027")
pdf(file.path(outdir, "rfam_truncation_overview.pdf"), width=10, height=7)
par(mar=c(5, 5, 3, 1))
bp <- barplot(trunc_values, names.arg=trunc_names, col=trunc_cols, ylim=c(0, max(trunc_values)*1.18), ylab="Accepted Rfam hits", las=1, main="Rfam hits by truncation state")
text(bp, trunc_values, labels=paste0(format(trunc_values, big.mark=","), " (", round(100*trunc_values/sum(trunc_values), 1), "%)"), pos=3, cex=.85)
dev.off()

fam$state <- with(fam, ifelse(full_hit_count > 0 & truncated_hit_count == 0, "Full only", ifelse(full_hit_count > 0 & truncated_hit_count > 0, "Full + truncated", "Truncated only")))
families <- unique(fam[, c("accession", "family")])
states <- c("Full only", "Full + truncated", "Truncated only")
mat <- matrix(0, nrow=nrow(families), ncol=length(states), dimnames=list(families$accession, states))
for (i in seq_len(nrow(fam))) mat[fam$accession[i], fam$state[i]] <- mat[fam$accession[i], fam$state[i]] + 1
families$label <- paste0(families$accession, "  ", families$family)
families$order <- order(rowSums(mat), decreasing=TRUE)
mat <- mat[families$order, , drop=FALSE]
families <- families[families$order, , drop=FALSE]
pdf(file.path(outdir, "rfam_family_prevalence.pdf"), width=12, height=15)
par(mar=c(5, 18, 4, 2))
barplot(t(mat), beside=FALSE, horiz=TRUE, names.arg=families$label, las=1, col=c("#2C7FB8", "#7FCDBB", "#F46D43"), xlim=c(0, 653), xlab="Assemblies with accepted hit", main="Rfam family prevalence")
legend("bottomright", legend=states, fill=c("#2C7FB8", "#7FCDBB", "#F46D43"), bty="n")
dev.off()

assembly <- aggregate(cbind(full_hit_count, truncated_hit_count) ~ assembly, fam, sum)
assembly$trunc_fraction <- with(assembly, truncated_hit_count/(full_hit_count + truncated_hit_count))
pdf(file.path(outdir, "rfam_assembly_truncation_fraction.pdf"), width=10, height=7)
par(mar=c(5, 5, 3, 1))
hist(100*assembly$trunc_fraction, breaks=seq(0, 100, by=5), col="#FDAE61", border="white", xlab="Truncated accepted hits (%)", ylab="Assemblies", main="Truncation fraction across assemblies")
dev.off()

write.table(data.frame(accession=families$accession, family=families$family, mat, check.names=FALSE), file.path(outdir, "rfam_family_prevalence.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
