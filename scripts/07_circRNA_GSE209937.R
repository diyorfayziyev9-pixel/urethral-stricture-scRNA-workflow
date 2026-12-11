# Step 7. GSE209937 circRNA microarray (3 urethral scar vs 3 normal), limma
suppressMessages(library(limma))
d <- read.delim(gzfile("data/GSE209937/GSE209937_processed_data.txt.gz"), skip=1, check.names=FALSE)
x <- as.matrix(d[, 5:10]); rownames(x) <- d[[1]]
x <- x[grepl("circ", rownames(x)), ]
grp <- factor(c("Scar","Scar","Scar","Normal","Normal","Normal"), levels=c("Normal","Scar"))
pos <- factor(c("p3","p4","p3","p4","p3","p4"))   # array position from GSM file names (_1_3 / _1_4)
x <- x[rowMeans(x) > quantile(rowMeans(x), 0.25), ]
for (des in list(model.matrix(~grp), model.matrix(~grp+pos))) {
  fit <- eBayes(lmFit(x, des)); tt <- topTable(fit, coef="grpScar", n=Inf)
  cat("design cols:", paste(colnames(des), collapse=" "), "| circRNAs tested:", nrow(tt),
      "| adj.P<0.05 & |logFC|>1:", sum(tt$adj.P.Val<0.05 & abs(tt$logFC)>1), "\n")
  print(tt[grepl("circ_0047339", rownames(tt)), c("logFC","P.Value","adj.P.Val")])
}
write.csv(tt, "results/T13_circRNA_scar_vs_normal_limma.csv")
cat("correlation between samples:\n"); print(round(cor(x), 2))
