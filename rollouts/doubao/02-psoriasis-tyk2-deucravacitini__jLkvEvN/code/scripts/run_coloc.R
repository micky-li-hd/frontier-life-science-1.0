#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(coloc))
res_dir <- "/app/analysis/results"
files <- list.files(res_dir, pattern="^coloc_QTD.*\\.tsv$", full.names=TRUE)
summary <- list()
for (f in files) {
  d <- read.delim(f, check.names=FALSE)
  if (nrow(d) < 50) next
  # Remove any non-finite or zero standard errors and duplicate SNP IDs.
  d <- d[is.finite(d$eqtl_beta) & is.finite(d$gwas_beta_alt) & d$eqtl_se>0 & d$standard_error>0,]
  d <- d[!duplicated(d$snp),]
  ds_gwas <- list(pvalues=d$gwas_p, beta=d$gwas_beta_alt, varbeta=d$gwas_varbeta,
                  MAF=d$gwas_MAF, N=d$gwas_N[1], s=d$gwas_s[1], type="cc",
                  snp=d$snp, position=d$eqtl_position)
  ds_eqtl <- list(pvalues=d$eqtl_p, beta=d$eqtl_beta, varbeta=d$eqtl_se^2,
                  MAF=d$eqtl_maf, N=d$eqtl_N[1], type="quant",
                  snp=d$snp, position=d$eqtl_position)
  fit <- tryCatch(coloc.abf(ds_gwas, ds_eqtl), error=function(e) e)
  label <- sub("^coloc_", "", sub("\\.tsv$", "", basename(f)))
  if (inherits(fit,"error")) {
    cat("ERROR",label,conditionMessage(fit),"\n")
    next
  }
  s <- fit$summary
  summary[[label]] <- data.frame(dataset=label, nsnps=unname(s["nsnps"]),
      PP.H0.abf=unname(s["PP.H0.abf"]), PP.H1.abf=unname(s["PP.H1.abf"]),
      PP.H2.abf=unname(s["PP.H2.abf"]), PP.H3.abf=unname(s["PP.H3.abf"]),
      PP.H4.abf=unname(s["PP.H4.abf"]))
  rr <- fit$results
  rr <- rr[order(-rr$SNP.PP.H4),]
  write.table(head(rr,50), file.path(res_dir,paste0("coloc_topSNPs_",label,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  cat(sprintf("%s n=%d H0=%.3g H1=%.3g H2=%.3g H3=%.3g H4=%.3g topH4snp=%s\n",
      label,nrow(rr),s["PP.H0.abf"],s["PP.H1.abf"],s["PP.H2.abf"],s["PP.H3.abf"],s["PP.H4.abf"],rr$snp[1]))
}
out <- do.call(rbind,summary)
write.table(out,file.path(res_dir,"coloc_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
