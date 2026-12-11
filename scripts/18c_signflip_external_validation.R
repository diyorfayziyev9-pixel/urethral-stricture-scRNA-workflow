# Step 18c. External validation as the discriminating step: keloid camera tests and rat
# direction agreement for the gene lists produced by the observed and sign-flipped paired designs.
suppressMessages(library(limma))
L <- read.csv("results/T35b_signflip_gene_lists.csv", colClasses="character")
k <- read.csv(gzfile("data/keloid/GSE158395_exp_fin_geo.csv.gz"), row.names=1, check.names=FALSE)
st <- ifelse(grepl("_LS_", colnames(k)), "LS", ifelse(grepl("_NL_", colnames(k)), "NL", "Healthy"))
pt <- ifelse(st=="Healthy", colnames(k), sub("_.*","",colnames(k))); k <- as.matrix(k[rowMeans(k) > 0, ])
s1 <- st!="NL"; g1 <- factor(st[s1], levels=c("Healthy","LS")); d1 <- model.matrix(~g1)
s2 <- st!="Healthy"; g2 <- factor(st[s2], levels=c("NL","LS")); p2 <- factor(pt[s2]); d2 <- model.matrix(~p2+g2)
rat <- read.csv("results/T14_rat_injury_day3_FPKM.csv"); rat$G <- toupper(rat$gene)
out <- list()
for (f in unique(L$flips)) {
  up <- L$gene[L$flips==f & L$direction=="UP"]; dn <- L$gene[L$flips==f & L$direction=="DOWN"]
  # signed set test: up genes positive, down genes negative (one combined directional set)
  for (cmp in c("vs healthy","vs non-lesional")) {
    X <- if (cmp=="vs healthy") k[,s1] else k[,s2]; d <- if (cmp=="vs healthy") d1 else d2
    co <- if (cmp=="vs healthy") "g1LS" else "g2LS"
    idx <- list(UP=which(rownames(X) %in% up), DOWN=which(rownames(X) %in% dn))
    idx <- idx[sapply(idx, length) > 0]
    cam <- camera(X, idx, design=d, contrast=co)
    for (s in rownames(cam)) {
      agree <- (s=="UP" & cam[s,"Direction"]=="Up") | (s=="DOWN" & cam[s,"Direction"]=="Down")
      out[[length(out)+1]] <- data.frame(flips=f, keloid=cmp, set=s, n=cam[s,"NGenes"],
        direction=cam[s,"Direction"], p=cam[s,"PValue"], agrees=agree)
    }
  }
  r <- rat[rat$G %in% c(up,dn),]; r$exp <- ifelse(r$G %in% up, 1, -1)
  out[[length(out)+1]] <- data.frame(flips=f, keloid="rat day 3", set="UP+DOWN", n=nrow(r),
     direction=sprintf("%d/%d consistent in expected direction", sum(r$consistent=="True" & sign(r$log2FC)==r$exp), nrow(r)),
     p=NA, agrees=NA)
}
res <- do.call(rbind, out); print(res)
write.csv(res, "results/T36_signflip_external_validation.csv", row.names=FALSE)
