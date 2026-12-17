# Non3nExonFinder: genome-wide analysis
# Run in the directory containing the original TxDb and RefSeq GTF files.
# All results are retained in R; no files or figures are written.

library(GenomicFeatures)
library(AnnotationDbi)
library(IRanges)
library(data.table)
setDTthreads(2L)

PROJECT_DIR <- getwd()
inputs <- data.table(species=c("Human", "Mouse"),
  txdb=file.path(PROJECT_DIR, c("txdb_human.sqlite", "txdb_mouse.sqlite")),
  gtf=file.path(PROJECT_DIR, c("GCF_000001405.40_GRCh38.p14_genomic.gtf.gz",
                              "GCF_000001635.27_GRCm39_genomic.gtf.gz")))
stopifnot(all(file.exists(c(inputs$txdb, inputs$gtf))))
NM <- "^NM_[0-9]+(\\.[0-9]+)?$"
pct <- function(n,d) ifelse(d>0, 100*n/d, NA_real_)

# 1. Official Select transcript accessions (exact versions)
read_select <- function(path) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  ids <- character()
  tag <- '(^|[;\t])[[:space:]]*tag[[:space:]]+"(RefSeq Select|MANE Select)"'
  tid <- '(^|[;\t])[[:space:]]*transcript_id[[:space:]]+"([^"]+)"'
  repeat {
    x <- readLines(con, n=100000L, warn=FALSE)
    if (!length(x)) break
    x <- x[!startsWith(x,"#") & grepl(tag,x,perl=TRUE)]
    stopifnot(all(grepl(tid,x,perl=TRUE)))
    matches <- regmatches(x,regexec(tid,x,perl=TRUE))
    ids <- union(ids,vapply(matches,function(z) z[3L],character(1)))
  }
  ids[grepl(NM,ids)]
}

# 2. Exon/CDS annotation using transcript-specific genomic overlap
get_ranges <- function(db, kind, ids) {
  gr <- if (kind=="exon") exonsBy(db,by="tx",use.names=FALSE) else cdsBy(db,by="tx",use.names=FALSE)
  d <- as.data.table(as.data.frame(gr[names(gr) %in% ids]))
  out <- d[,.(tx_id=as.character(group_name),chr=as.character(seqnames),
              strand=as.character(strand),start=as.integer(start),end=as.integer(end))]
  if (kind=="exon") out[,exon_rank:=as.integer(d$exon_rank)]
  unique(out)
}

annotate_exons <- function(e, cds) {
  e[,`:=`(row_id=.I,exon_len=end-start+1L,cds_bp=0L)]
  key <- c("tx_id","chr","strand","start","end")
  setkeyv(cds,key)
  h <- foverlaps(e,cds,by.x=key,by.y=key,type="any",nomatch=NULL)
  h <- unique(h[,.(row_id,lo=pmax(start,i.start),hi=pmin(end,i.end))])
  w <- h[,.(bp=sum(hi-lo+1L),n=.N),by=row_id]
  # Check for overlapping CDS intervals to prevent double-counting.
  m <- h[row_id %in% w[n>1L,row_id],.(bp_union=sum(width(reduce(IRanges(lo,hi))))),by=row_id]
  if (nrow(m)) stopifnot(all(w[m,on="row_id",bp==i.bp_union]))
  e[w,on="row_id",cds_bp:=as.integer(i.bp)]
  stopifnot(all(e$cds_bp>=0L & e$cds_bp<=e$exon_len))
  e[,max_rank:=max(exon_rank),by=tx_id]
  e[,`:=`(cds_only=cds_bp==exon_len,non3n=cds_bp>0L & cds_bp%%3L!=0L,
           internal=exon_rank>1L & exon_rank<max_rank,
           exon_key=paste(chr,start,end,strand,sep=":"))]
  e[,candidate:=cds_only & non3n & internal]
  e[,row_id:=NULL][]
}

# 3. Species-level analysis; exclude whole genes with ambiguous/invalid models.
analyze <- function(sp, txdb_path, gtf_path) {
  db <- AnnotationDbi::loadDb(txdb_path)
  raw <- as.data.table(suppressMessages(AnnotationDbi::select(db,
    keys=AnnotationDbi::keys(db,keytype="GENEID"),keytype="GENEID",columns=c("TXNAME","TXID"))))
  catalog <- unique(raw[!is.na(GENEID) & !is.na(TXNAME) & !is.na(TXID) & grepl(NM,TXNAME),
    .(gene=as.character(GENEID),tx_name=as.character(TXNAME),tx_id=as.character(TXID))])
  bad_names <- catalog[,.(bad=uniqueN(tx_id)!=1L | uniqueN(gene)!=1L),by=tx_name][bad==TRUE,tx_name]
  bad_ids <- catalog[,.(bad=uniqueN(tx_name)!=1L | uniqueN(gene)!=1L),by=tx_id][bad==TRUE,tx_id]
  bad_genes <- catalog[tx_name %in% bad_names | tx_id %in% bad_ids,unique(gene)]
  qc <- catalog[,.(n_nm=uniqueN(tx_name)),by=gene]
  qc[,exclusion:=fcase(n_nm<2L,"Single NM transcript",gene %in% bad_genes,"Ambiguous transcript mapping",default="Included")]
  catalog <- catalog[gene %in% qc[exclusion=="Included",gene]]
  e <- get_ranges(db,"exon",catalog$tx_id); cds <- get_ranges(db,"cds",catalog$tx_id)
  bad_rank <- e[,.(bad=anyNA(exon_rank) || anyDuplicated(exon_rank)>0L ||
    !identical(sort(exon_rank),seq_len(.N)) || uniqueN(chr)!=1L || uniqueN(strand)!=1L ||
    !all(strand %in% c("+","-")) || any(start>end) ||
    anyDuplicated(paste(chr,start,end,strand))>0L),by=tx_id][bad==TRUE,tx_id]
  bad_ids <- c(setdiff(catalog$tx_id,e$tx_id),setdiff(catalog$tx_id,cds$tx_id),bad_rank)
  bad_genes <- catalog[tx_id %in% bad_ids,unique(gene)]
  qc[gene %in% bad_genes,exclusion:="Missing/ambiguous exon or CDS structure"]
  catalog <- catalog[!gene %in% bad_genes]
  e <- annotate_exons(e[tx_id %in% catalog$tx_id],cds[tx_id %in% catalog$tx_id])
  e <- merge(e,catalog,by="tx_id")
  zero_cds <- e[,.(bp=sum(cds_bp)),by=tx_id][bp==0L,tx_id]
  bad_genes <- unique(c(e[tx_id %in% zero_cds,gene],e[,.(bad=uniqueN(chr)!=1L | uniqueN(strand)!=1L),by=gene][bad==TRUE,gene]))
  qc[gene %in% bad_genes,exclusion:="No CDS overlap or multiple chromosomes/strands"]
  catalog <- catalog[!gene %in% bad_genes]; e <- e[!gene %in% bad_genes]
  stopifnot(nrow(e)>0L,uniqueN(e$tx_id)==nrow(catalog),!anyDuplicated(e[,.(gene,tx_id,exon_key)]))

  # A/B: four nested candidate sets and shared/union exon fraction.
  u <- e[,.(n_tx_with_boundary=.N,all_cds_only=all(cds_only),all_non3n=all(non3n),
            all_internal=all(internal),n_tx_candidate=sum(candidate)),by=.(gene,exon_key)]
  u[catalog[,.(n_total=.N),by=gene],on="gene",n_total:=i.n_total]
  u[,common_all:=n_tx_with_boundary==n_total]
  u[,common_cds_only:=common_all & all_cds_only]
  u[,common_non3n:=common_cds_only & all_non3n]
  u[,shared_internal_non3n:=common_non3n & all_internal]
  stopifnot(all(u$shared_internal_non3n==(u$n_tx_candidate==u$n_total)))
  g <- u[,.(n_tx=first(n_total),n_union=.N,n_common=sum(common_all),n_cds_only=sum(common_cds_only),
            n_non3n=sum(common_non3n),n_shared_internal_non3n=sum(shared_internal_non3n)),by=gene]
  g[e[,.(n_exon_instances=.N),by=gene],on="gene",n_exon_instances:=i.n_exon_instances]
  g[,shared_fraction:=n_common/n_union]
  stopifnot(nrow(g)==qc[exclusion=="Included",.N],all(g[qc[exclusion=="Included"],on="gene",n_tx==i.n_nm]))

  # C: identify unique Select transcripts with exact accession-version matching.
  tags <- read_select(gtf_path)
  stem <- function(x) sub("\\.[0-9]+$","",x)
  mismatch <- catalog[stem(tx_name) %in% stem(setdiff(tags,catalog$tx_name)),unique(gene)]
  tagged <- catalog[tx_name %in% tags]
  s <- merge(g[,.(gene,n_tx,n_shared_internal_non3n)],tagged[,.(n_tagged=.N),by=gene],by="gene",all.x=TRUE)
  s[is.na(n_tagged),n_tagged:=0L]
  s[,select_status:=fcase(gene %in% mismatch,"Version mismatch",n_tagged==0L,"No exact Select tag",
                         n_tagged>1L,"Multiple Select tags",default="Unique Select")]
  chosen <- tagged[gene %in% s[select_status=="Unique Select",gene]]
  s[chosen,on="gene",select_tx:=i.tx_name]
  r <- merge(e[candidate==TRUE,.(gene,tx_id,exon_key,chr,strand,start,end,exon_rank,cds_bp)],
             chosen,by=c("gene","tx_id"))
  r <- merge(r,u,by=c("gene","exon_key"))
  r[,retained:=shared_internal_non3n]
  s[,`:=`(n_select_candidates=NA_integer_,n_retained=NA_integer_)]
  s[select_status=="Unique Select",`:=`(n_select_candidates=0L,n_retained=0L)]
  s[r[,.(n_select_candidates=.N,n_retained=sum(retained)),by=gene],on="gene",
    `:=`(n_select_candidates=i.n_select_candidates,n_retained=i.n_retained)]
  stopifnot(all(s[select_status=="Unique Select",n_retained==n_shared_internal_non3n]))
  s[,`:=`(n_lost=n_select_candidates-n_retained,retention_fraction=ifelse(n_select_candidates>0L,n_retained/n_select_candidates,NA_real_))]
  s[,comparison:=fcase(select_status!="Unique Select","Not assessed",n_select_candidates==0L,"No Select candidate",
      n_lost==0L,"All retained",n_retained==0L,"None retained",default="Partially retained")]

  # D: first failed criterion; split boundary failures by >=1 bp exonic overlap.
  d <- copy(r[retained==FALSE])
  stopifnot(all(d[common_cds_only==TRUE,common_non3n]))
  d[,`:=`(reason4D=fcase(!common_all,"Boundary",!common_cds_only,"Not CDS-only",default="Not internal"),
           n_tx_any_overlap=as.integer(n_total),n_tx_alt_boundary=0L,n_tx_no_overlap=0L,row_id=.I)]
  if (nrow(d[reason4D=="Boundary"])) {
    key <- c("gene","chr","strand","start","end")
    ex <- unique(e[gene %in% d[reason4D=="Boundary",gene],.(gene,tx_id,chr,strand,start,end)])
    setkeyv(ex,key)
    h <- foverlaps(d[reason4D=="Boundary",.(row_id,gene,chr,strand,start,end)],ex,
                   by.x=key,by.y=key,type="any",nomatch=NULL)
    hits <- h[,.(n_overlap=uniqueN(tx_id),n_exact=uniqueN(tx_id[start==i.start & end==i.end])),by=row_id]
    stopifnot(nrow(hits)==nrow(d[reason4D=="Boundary"]),all(d[hits,on="row_id",n_tx_with_boundary==i.n_exact]))
    d[hits,on="row_id",`:=`(n_tx_any_overlap=i.n_overlap,n_tx_alt_boundary=i.n_overlap-i.n_exact,n_tx_no_overlap=n_total-i.n_overlap)]
    d[reason4D=="Boundary",reason4D:=fcase(n_tx_alt_boundary>0L & n_tx_no_overlap>0L,"Both boundary patterns",
        n_tx_alt_boundary>0L,"Alternative boundary only",n_tx_no_overlap>0L,"No exonic overlap only")]
  }
  stopifnot(!anyNA(d$reason4D),all(d$n_tx_alt_boundary>=0L & d$n_tx_no_overlap>=0L),
    all(d$n_tx_alt_boundary+d$n_tx_no_overlap==d$n_total-d$n_tx_with_boundary))
  check <- s[select_status=="Unique Select",.(gene,n_lost,n_check=0L)]
  check[d[,.(n_check=.N),by=gene],on="gene",n_check:=i.n_check]
  stopifnot(all(check$n_lost==check$n_check),sum(check$n_lost)==nrow(d))
  removed <- u[common_non3n==TRUE & shared_internal_non3n==FALSE]
  stopifnot(nrow(removed)==sum(g$n_non3n-g$n_shared_internal_non3n))
  out <- list(g=g,s=s,r=r,D_detail=d,removed=removed,qc=qc)
  lapply(out,function(x) {x[,species:=sp]; x[]})
}

# 4. Run both species and collect the results in memory.
results <- lapply(seq_len(nrow(inputs)),function(i) analyze(inputs$species[i],inputs$txdb[i],inputs$gtf[i]))
combine <- function(nm) rbindlist(lapply(results,`[[`,nm),use.names=TRUE)
g <- combine("g"); s <- combine("s"); r <- combine("r")
D_detail <- combine("D_detail"); removed_keys <- combine("removed"); qc <- combine("qc")
cohort <- g[,.(n_genes=.N,n_transcripts=sum(n_tx),n_exon_instances=sum(n_exon_instances)),by=species]

# 5. Figure 4A-D numerical summaries (no plotting).
A <- melt(g[,.(species,gene,n_common,n_cds_only,n_non3n,n_shared_internal_non3n)],
          id.vars=c("species","gene"),variable.name="stage",value.name="n_exons")
A <- A[,.(n_genes=.N,n_with_candidate=sum(n_exons>0L),n_exon_keys=sum(n_exons)),by=.(species,stage)]
A[,percent:=pct(n_with_candidate,n_genes)]
g[,tx_bin:=cut(n_tx,c(1,2,4,9,19,Inf),labels=c("2","3 to 4","5 to 9","10 to 19","20+"))]
B <- g[,.(n_genes=.N,median_shared_pct=100*as.numeric(median(shared_fraction)),
          q1_shared_pct=100*as.numeric(quantile(shared_fraction,.25)),
          q3_shared_pct=100*as.numeric(quantile(shared_fraction,.75))),by=.(species,tx_bin)]
setorder(B,species,tx_bin)
rho <- g[,.(spearman_rho=if(uniqueN(n_tx)>1L && uniqueN(shared_fraction)>1L)
    cor(n_tx,shared_fraction,method="spearman") else NA_real_),by=species]
C <- s[select_status=="Unique Select",.(n_select_eligible=.N,n_select_positive=sum(n_select_candidates>0L),
    n_all_retained=sum(comparison=="All retained"),n_partial=sum(comparison=="Partially retained"),
    n_none_retained=sum(comparison=="None retained"),n_any_loss=sum(n_lost>0L),
    n_select_exon_keys=sum(n_select_candidates),n_lost_exon_keys=sum(n_lost)),by=species]
C <- merge(cohort[,.(species,n_multi_genes=n_genes)],C,by="species",all.x=TRUE)
for (col in setdiff(names(C),"species")) set(C,which(is.na(C[[col]])),col,0L)
C[,`:=`(select_coverage_pct=pct(n_select_eligible,n_multi_genes),all_retained_pct=pct(n_all_retained,n_select_positive),partial_retained_pct=pct(n_partial,n_select_positive),
    none_retained_pct=pct(n_none_retained,n_select_positive),any_loss_pct=pct(n_any_loss,n_select_positive),
    pooled_candidate_loss_pct=pct(n_lost_exon_keys,n_select_exon_keys))]
D <- CJ(species=inputs$species,reason4D=c("No exonic overlap only","Alternative boundary only",
    "Both boundary patterns","Not CDS-only","Not internal"))
D[,n_lost_keys:=0L]
D[D_detail[,.(n_lost_keys=.N),by=.(species,reason4D)],on=.(species,reason4D),n_lost_keys:=i.n_lost_keys]
D[,total_lost_keys:=sum(n_lost_keys),by=species]
D[,pct_lost_keys:=pct(n_lost_keys,total_lost_keys)]
stopifnot(all(C$n_all_retained+C$n_partial+C$n_none_retained==C$n_select_positive),
  all(C[D[,.(n_D=sum(n_lost_keys)),by=species],on="species",n_lost_exon_keys==i.n_D]))
QC_4A <- g[,.(total_genes=.N,genes_non3n=sum(n_non3n>0L),genes_internal=sum(n_shared_internal_non3n>0L),
    exons_non3n=sum(n_non3n),exons_internal=sum(n_shared_internal_non3n),exons_removed=sum(n_non3n-n_shared_internal_non3n),
    genes_affected=sum(n_non3n>n_shared_internal_non3n),genes_lost_all=sum(n_non3n>0L & n_shared_internal_non3n==0L)),by=species]
QC_4A[,`:=`(pct_non3n=pct(genes_non3n,total_genes),pct_internal=pct(genes_internal,total_genes),
           pct_exon_keys_removed=pct(exons_removed,exons_non3n))]
QC_4A[,pct_difference_points:=pct_non3n-pct_internal]
QC_4A_genes <- g[n_non3n>n_shared_internal_non3n,.(species,gene,n_tx,n_non3n,n_shared_internal_non3n,n_removed=n_non3n-n_shared_internal_non3n)]

# Print only; g, s, r, D_detail and removed_keys remain available for inspection.
for (nm in c("cohort","A","B","rho","C","D","QC_4A","QC_4A_genes")) {
  cat("\n",nm,"\n",sep="")
  print(as.data.frame(get(nm)),digits=12,row.names=FALSE)
}
