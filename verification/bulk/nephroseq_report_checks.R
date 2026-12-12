# Run from the project root: Rscript nephroseq_report_checks.R [output_directory].
# Uses only base R; does not extract or redistribute source patient records.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "."
dir.create(out, recursive=TRUE, showWarnings=FALSE)
stopifnot(dir.exists(out))
archive <- "data/bulk(1).zip"
prefix <- "bulk/nephroseq_figure5_raw/"
read_member <- function(path, skip=0) {
    con <- unz(archive,path,open="rt",encoding="UTF-8")
    on.exit(close(con))
    read.csv(con,skip=skip,check.names=FALSE,stringsAsFactors=FALSE)
}
clinical <- read.csv("data/bulk/nephroseq_clinical.csv")
inside <- read_member("bulk/nephroseq_clinical.csv")
stopifnot(nrow(clinical)==nrow(inside),all.equal(clinical$sample_name,inside$sample_name)==TRUE, isTRUE(all.equal(clinical$egfr,inside$egfr)),isTRUE(all.equal(clinical$proteinuria,inside$proteinuria)))
ju <- clinical[clinical$dataset=="Ju CKD TubInt",]
schmid <- clinical[clinical$dataset=="Schmid Diabetes TubInt",]
index <- read_member(paste0(prefix,"nephroseq_figure5_index.csv"))
names(index)[1] <- 'file'
inputs <- subset(unzip(archive,list=TRUE), grepl("figure5_raw/.*[.]csv$",Name))
stopifnot(!anyDuplicated(index$file), length(setdiff(basename(inputs$Name),
                                       c(index$file,"nephroseq_figure5_index.csv")))==0)
mapping <- read.csv("audit_20261209/tables/clinical_sample_mapping_audit.csv")
shared <- subset(mapping,sample_name!="" & !is.na(sample_name))
stopifnot(nrow(shared)==184,!anyDuplicated(shared$sample_name))
checks <- list()
direct <- list()
for (i in seq_len(nrow(index))) {
    row <- index[i,]
    member <- paste0(prefix,row$file)
    tab <- read_member(member,skip=3)
    # Nephroseq export columns: sample name, endpoint and median-centered reporter expression.
    allok <- complete.cases(tab[,2:3])
    stopifnot(is.numeric(tab[[2]]),is.numeric(tab[[3]]),all(allok))
    rr <- if (!any(diff(range(tab[[2]]))==0) && !any(diff(range(tab[[3]]))==0)) {
        cor.test(tab[[2]],tab[[3]],method="pearson")
    } else NULL
    checks[[i]] <- data.frame(file=row$file,gene=row$gene,dataset=row$dataset,
        endpoint=row$phenotype,analysis_id=row$analysis_id,subset=row$sample_subset,
        reporter=row$reporter,raw_endpoint_label=names(tab)[2],index_n=row$n,rows=nrow(tab),
        index_r=row$r_value,recalc_pearson_r=if(is.null(rr)) NA else unname(rr$estimate),
        index_p=row$p_value,recalc_pearson_p=if(is.null(rr)) NA else rr$p.value)
    if (row$dataset=="Ju CKD TubInt" && row$phenotype=="GFR") {
       ord <- match(tab[[1]],ju$sample_name)
       stopifnot(!anyNA(ord), !anyDuplicated(ord), nrow(tab)==nrow(ju),
                 all(tab[[2]]==ju$egfr_source_value[ord]),
                 all(ju$egfr_method[ord]=="MDRD"), all(ju$egfr_source_scale[ord]=="log2"))
       subset_id <- match(shared$sample_name,tab[[1]])
       stopifnot(!anyNA(subset_id))
       raw_matches <- data.frame(diagnosis=shared$diagnosis,log2gfr=tab[[2]][subset_id],
                              log2expr=tab[[3]][subset_id])
       for (g in c("Ju_matched","Ju_DN")) {
           raw_subset <- if (g=="Ju_DN") subset(raw_matches,grepl("Diabetic",diagnosis)) else raw_matches
           ct <- cor.test(raw_subset$log2gfr,raw_subset$log2expr,method="spearman",exact=FALSE)
           direct[[length(direct)+1L]] <- data.frame(cohort=g,n=nrow(raw_subset),
               gene=row$gene,reporter=row$reporter,rho=unname(ct$estimate),p=ct$p.value)
       }
    }
}
v <- do.call(rbind,checks)
raw_corr <- do.call(rbind,direct)
raw_corr$q_across_reporters <- ave(raw_corr$p,raw_corr$cohort,FUN=function(x)p.adjust(x,"BH"))
matched <- read.csv("audit_20261209/tables/clinical_recheck_22genes.csv")
names(matched)[1] <- 'cohort'
raw_corr$geo_cohort <- ifelse(raw_corr$cohort=="Ju_DN","Ju_DKD_only","Ju_All")
raw_corr <- merge(raw_corr,matched[,c("cohort","gene","rho","p","fdr")],
  by.x=c("geo_cohort","gene"),by.y=c("cohort","gene"),suffixes=c("_export","_GEO"),all.x=TRUE)
write.csv(v,file.path(out,"nephroseq_325_report_checks.csv"),row.names=FALSE,na="")
write.csv(raw_corr,file.path(out,"nephroseq_reporter_vs_GEO_spearman.csv"),row.names=FALSE,na="")
s <- data.frame(indexed_reports=nrow(v),unique_genes=length(unique(v$gene)),
 unique_studies=length(unique(v$dataset)),total_sample_measurements=sum(v$rows),
 report_counts_match=sum(v$rows==v$index_n),recomputed_correlations=sum(is.finite(v$recalc_pearson_r)),
 max_abs_r_delta=max(abs(v$index_r-v$recalc_pearson_r),na.rm=TRUE),
 max_abs_p_delta=max(abs(v$index_p-v$recalc_pearson_p),na.rm=TRUE),
 ju_gfr_reports=sum(v$dataset=="Ju CKD TubInt" & v$endpoint=="GFR"),
 ju_log2_gfr_matched=nrow(ju),
 ju_max_abs_backtransform_error=max(abs(2^ju$egfr_source_value-ju$egfr)),
 schmid_max_abs_backtransform_error=max(abs(2^schmid$proteinuria_source_value-schmid$proteinuria)),
 schmid_cached_records=nrow(schmid),schmid_original_reports=sum(grepl("Schmid",v$dataset)),
 shared_ju= nrow(shared),shared_ju_DN=sum(grepl("Diabetic",shared$diagnosis)))
write.csv(s,file.path(out,"nephroseq_archive_summary.csv"),row.names=FALSE)
print(s)
print(subset(raw_corr, gene %in% c("LPCAT3","FN1","ACSL4","ALOX5")))
