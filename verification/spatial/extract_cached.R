args = commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1)
dir.create(args[1], recursive=TRUE, showWarnings=FALSE)
for(id in c('27-10042','27-10071')) {
  s=readRDS(file.path('data','processed',paste0('spatial_',id,'_scored.rds')))
  m=attr(s,'meta.data'); m$barcode=rownames(m)
  cols=c('barcode','nCount_Spatial','PT_Injured','Fibroblast','LPCAT3','Lipid_Reprog_Score','SenMayo_Score','Fibrosis_Score');stopifnot(all(cols %in% names(m)))
  write.csv(m[,cols],file.path(args[1],paste0(id,'_cache.csv')),row.names=FALSE)
}
