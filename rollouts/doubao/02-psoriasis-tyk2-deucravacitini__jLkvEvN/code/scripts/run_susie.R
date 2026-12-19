#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(susieR))
res_dir <- "/app/analysis/results"
d <- read.delim(file.path(res_dir,"susie_gwas_variants.tsv"),check.names=FALSE)
R <- as.matrix(read.table(file.path(res_dir,"susie_ld_EUR.tsv"),check.names=FALSE))
stopifnot(nrow(d)==nrow(R),nrow(R)==ncol(R))
set.seed(20261217)
fit <- susie_rss(z=d$z,R=R,n=103614,L=10,estimate_residual_variance=TRUE,
                 estimate_prior_variance=TRUE,max_iter=1000,verbose=TRUE)
cat('converged',fit$converged,'iterations',fit$niter,'\n')
cat('credible sets',length(fit$sets$cs),'\n')
print(fit$sets$cs)
cat('purity\n'); print(fit$sets$purity)
pip <- data.frame(pos=d$pos,ref=d$ref,alt=d$alt,maf=d$maf,beta=d$beta,se=d$se,z=d$z,p=d$p,
                  pip=fit$pip,cs=NA_character_,stringsAsFactors=FALSE)
if (length(fit$sets$cs)) {
 for (nm in names(fit$sets$cs)) {
  idx <- fit$sets$cs[[nm]]
  pip$cs[idx] <- ifelse(is.na(pip$cs[idx]),nm,paste(pip$cs[idx],nm,sep=';'))
  cat('\nCS',nm,'size',length(idx),'\n')
  ord <- idx[order(-fit$pip[idx])]
  print(head(pip[ord,],20),row.names=FALSE)
 }
}
write.table(pip,file.path(res_dir,'susie_gwas_pip.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(fit,file.path(res_dir,'susie_gwas_fit.rds'))
