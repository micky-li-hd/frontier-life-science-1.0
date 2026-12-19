#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(limma))
options(stringsAsFactors=FALSE)
data_dir <- "/app/analysis/data"
res_dir <- "/app/analysis/results"
logcpm_df <- read.delim(file.path(data_dir,"GSE216458_log2cpm_median_ratio.tsv"), check.names=FALSE, row.names=1)
ann <- read.delim(file.path(data_dir,"GSE216458_sample_annotation.tsv"), check.names=FALSE)
stopifnot(all(ann$column %in% colnames(logcpm_df)))
logcpm <- as.matrix(logcpm_df[,ann$column])
cat("genes tested",nrow(logcpm),"samples",ncol(logcpm),"\n")

make_response <- function(treatment, base="UNSTIM") {
  donors <- unique(ann$donor)
  out <- list()
  for (donor in donors) {
    a <- ann[ann$donor==donor,]
    tr <- a$column[a$treatment==treatment]
    ba <- a$column[a$treatment==base]
    if (length(tr)==1 && length(ba)==1) {
      out[[donor]] <- logcpm[,tr] - logcpm[,ba]
    }
  }
  do.call(cbind,out)
}
make_increment <- function() {
  donors <- unique(ann$donor); out <- list()
  for (donor in donors) {
    a <- ann[ann$donor==donor,]
    co <- a$column[a$treatment=="IL1B_IL23"]
    il1b <- a$column[a$treatment=="IL1B"]
    if (length(co)==1 && length(il1b)==1) out[[donor]] <- logcpm[,co]-logcpm[,il1b]
  }
  do.call(cbind,out)
}
responses <- list(IL23=make_response("IL23"), IL12=make_response("IL12"),
                  IL1B=make_response("IL1B"), IL1B_IL23=make_response("IL1B_IL23"),
                  IL23_INCREMENT_IL1B=make_increment())
write.table(data.frame(gene=rownames(logcpm)),file.path(res_dir,"limma_placeholder.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
summary_rows <- list()
for (nm in names(responses)) {
  mat <- responses[[nm]]
  donors <- colnames(mat)
  geno <- ann$genotype[match(donors,ann$donor)]
  keep_d <- geno %in% c("HC","TYK2_P1104A")
  mat2 <- mat[,keep_d,drop=FALSE]
  geno2 <- factor(geno[keep_d],levels=c("HC","TYK2_P1104A"))
  design <- model.matrix(~geno2)
  colnames(design) <- c("HC","P1104A_vs_HC")
  fit <- lmFit(mat2,design)
  fit <- eBayes(fit, trend=TRUE, robust=TRUE)
  tt <- topTable(fit,coef="P1104A_vs_HC",number=Inf,sort.by="P",adjust.method="BH")
  tt$gene <- rownames(tt)
  tt$contrast <- nm
  tt$null_response <- NA_real_
  if ("TYK2_NULL" %in% geno) {
    null_col <- donors[geno=="TYK2_NULL"][1]
    tt$null_response <- mat[rownames(tt),null_col]
  }
  write.table(tt,file.path(res_dir,paste0("limma_P1104A_",nm,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  n5 <- sum(tt$adj.P.Val<0.05)
  n10 <- sum(tt$adj.P.Val<0.10)
  summary_rows[[nm]] <- data.frame(contrast=nm,genes=nrow(tt),FDR05=n5,FDR10=n10,
      median_logFC=median(tt$logFC),top_gene=tt$gene[1],top_logFC=tt$logFC[1],top_p=tt$P.Value[1],top_q=tt$adj.P.Val[1])
  cat("\n###",nm,"FDR<0.05",n5,"FDR<0.10",n10,"\n")
  print(head(tt[,c("gene","logFC","AveExpr","t","P.Value","adj.P.Val","null_response")],20),row.names=FALSE)
}
summary <- do.call(rbind,summary_rows)
write.table(summary,file.path(res_dir,"limma_P1104A_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("\nSUMMARY\n"); print(summary,row.names=FALSE)
