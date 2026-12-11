# Step 8. Cross-tissue validation of the urethral-scar fibroblast programme in keloid data
suppressMessages(library(limma))
cand <- c("THBS1","LOX","SFRP2","APOE","SERPINE1","POSTN","COL11A1","COL10A1","C3","PTGDS","CCL19")
ur <- read.csv("results/T11_DE_pureFibroblast_PAIRED.csv", row.names=1)
sig <- ur[!is.na(ur$padj) & ur$padj < 0.1 & abs(ur$log2FoldChange) > 0.585, ]
sig <- sig[!grepl("^ENSG|^HSPA|^HSPH|^DNAJ", rownames(sig)), ]          # drop unannotated + dissociation stress genes
up <- rownames(sig)[sig$log2FoldChange > 0]; dn <- rownames(sig)[sig$log2FoldChange < 0]
cat("Urethral scar signature: UP =", paste(up, collapse=","), "| DOWN =", paste(dn, collapse=","), "\n\n")

report <- function(fit, coef, X, label) {
  tt <- topTable(fit, coef=coef, n=Inf)
  cat("====", label, "\n"); print(round(tt[intersect(cand, rownames(tt)), c("logFC","P.Value","adj.P.Val")], 4))
  idx <- list(UP=which(rownames(X) %in% up), DOWN=which(rownames(X) %in% dn))
  cam <- camera(X, idx, design=fit$design, contrast=coef); print(cam)
  tt$dataset <- label; tt$gene <- rownames(tt); tt
}

## A. GSE158395 keloid skin RNA-seq (log expression)
k <- read.csv(gzfile("data/keloid/GSE158395_exp_fin_geo.csv.gz"), row.names=1, check.names=FALSE)
st <- ifelse(grepl("_LS_", colnames(k)), "LS", ifelse(grepl("_NL_", colnames(k)), "NL", "Healthy"))
pt <- ifelse(st == "Healthy", colnames(k), sub("_.*", "", colnames(k)))
k <- as.matrix(k[rowMeans(k) > 0, ])
# A1: lesional keloid vs healthy skin
s1 <- st != "NL"; g1 <- factor(st[s1], levels=c("Healthy","LS")); d1 <- model.matrix(~g1)
r1 <- report(eBayes(lmFit(k[, s1], d1)), "g1LS", k[, s1], "GSE158395 keloid lesional vs healthy skin")
# A2: lesional vs non-lesional, same patients (patient as blocking factor via fixed effect)
s2 <- st != "Healthy"; g2 <- factor(st[s2], levels=c("NL","LS")); p2 <- factor(pt[s2]); d2 <- model.matrix(~p2 + g2)
r2 <- report(eBayes(lmFit(k[, s2], d2)), "g2LS", k[, s2], "GSE158395 keloid lesional vs non-lesional (paired)")

## B. GSE7890 cultured fibroblasts, keloid vs non-keloid (normal skin + normal scar), hydrocortisone as covariate
m <- read.delim(gzfile("data/keloid/GSE7890_series_matrix.txt.gz"), comment.char="!", row.names=1, check.names=FALSE)
hdr <- readLines(gzfile("data/keloid/GSE7890_series_matrix.txt.gz"))
chars <- grep("^!Sample_characteristics_ch1", hdr, value=TRUE)
getc <- function(key) { l <- chars[grepl(key, chars)][1]; gsub('"|.*: ', "", strsplit(l, "\t")[[1]][-1]) }
dis <- getc("Disorder"); hc <- getc("Condition"); strain <- getc("strain")
ann <- read.delim(gzfile("data/keloid/GPL570.annot.gz"), skip=27, quote="", check.names=FALSE)[, c("ID","Gene symbol")]
m <- as.matrix(m); if (max(m, na.rm=TRUE) > 50) m <- log2(pmax(m, 1))
sym <- ann$`Gene symbol`[match(rownames(m), ann$ID)]
ok <- !is.na(sym) & sym != "" & !grepl("///", sym); m <- m[ok, ]; sym <- sym[ok]
m <- avereps(m, ID=sym)                                          # collapse probes to genes (mean)
kel <- factor(ifelse(dis == "keloid", "Keloid", "Control"), levels=c("Control","Keloid")); hcf <- factor(hc)
d3 <- model.matrix(~kel + hcf); cor3 <- duplicateCorrelation(m, d3, block=strain)$consensus
f3 <- eBayes(lmFit(m, d3, block=strain, correlation=cor3))
r3 <- report(f3, "kelKeloid", m, sprintf("GSE7890 keloid vs control fibroblasts (strain block, rho=%.2f)", cor3))
write.csv(rbind(r1, r2, r3), "results/T15_keloid_validation_all_genes.csv", row.names=FALSE)
