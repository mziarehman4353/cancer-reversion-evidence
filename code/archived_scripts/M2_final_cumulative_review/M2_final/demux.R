library(Seurat)
library(Matrix)
a <- read.delim("rna_multiplexing_key.tsv", stringsAsFactors=FALSE)
a$tag <- paste0("BC",a$tag)
for (pool in 1:2) {
 x <- Read10X_h5(sprintf("data_crispr_filtered_count_matrix_pool%d.h5",pool))
 d <- CreateSeuratObject(counts=x[["Gene Expression"]])
 h <- x[["Antibody Capture"]]; d[["HTO"]] <- CreateAssayObject(counts=h[rowSums(h)>10000,])
 d <- NormalizeData(d,assay="HTO",normalization.method="CLR",verbose=FALSE)
 set.seed(2026); d <- HTODemux(d,assay="HTO",positive.quantile=.99)
 m <- d@meta.data; key <- a[a$pool==pool,]; stopifnot(!anyDuplicated(key$tag))
 m$line <- key$line[match(m$HTO_classification,key$tag)]; m$medium <- key$medium[match(m$HTO_classification,key$tag)]
 d[["percent.mt"]] <- PercentageFeatureSet(d,pattern="^MT-"); m$percent.mt <- d$percent.mt
 keep <- m$HTO_classification.global=="Singlet" & !is.na(m$line) & !is.na(m$medium) & m$nFeature_RNA>2000 & m$percent.mt<20
 write.csv(m,file=sprintf("cell_audit_pool%d.csv",pool))
 counts <- GetAssayData(d,assay="RNA",layer="counts"); m <- m[keep,]; counts <- counts[,rownames(m),drop=FALSE]
 groups <- paste(m$line,m$medium,sep="|"); u <- unique(groups)
 agg <- sapply(u,function(g) Matrix::rowSums(counts[,groups==g,drop=FALSE])); colnames(agg)<-u
 write.csv(agg,sprintf("pseudobulk_pool%d.csv",pool)); write.csv(as.data.frame(table(groups)),sprintf("group_counts_pool%d.csv",pool),row.names=FALSE)
}
