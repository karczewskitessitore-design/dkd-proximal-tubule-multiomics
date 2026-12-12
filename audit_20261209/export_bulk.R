P <- getwd()
O <- file.path(P, 'audit_20261209', 'tables')
dir.create(O, recursive=TRUE, showWarnings=FALSE)
w <- function(x,n) write.csv(x,file.path(O,n),row.names=FALSE,fileEncoding='UTF-8')
h<-read.csv(file.path(P,'results/bulk_ml/final_ml_hub_genes.csv'))$hub_gene
for(id in c('GSE96804','GSE30528','GSE30529','GSE104954')) {
 z<-readRDS(file.path(P,paste0('data/bulk/',id,'_cleaned.rds')))
 meta<-if(!is.null(z$pdata))z$pdata else z$meta
 w(meta,paste0(id,'_sample_metadata.csv'))
 e<-t(z$expr[intersect(c(h,'ACSL4','ALOX5','PPARG','CDKN1A','HAVCR1','VCAM1','RORA','PTGER3','CYSLTR1','PPARA','VDR','COL1A1','ACTA2','TGFB1'),rownames(z$expr)),,drop=FALSE])
 d<-data.frame(sample_id=rownames(e),e,check.names=FALSE)
 if(!is.null(z$group))d$group<-as.character(z$group)
 w(d,paste0(id,'_audit_expression.csv'))
}
print('Base-R export complete; no original files modified')
