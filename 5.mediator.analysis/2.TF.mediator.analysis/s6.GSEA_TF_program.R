library(clusterProfiler)
library(org.Hs.eg.db)
argv <- commandArgs(TRUE)

custom_gmt <- read.gmt("8.bone.related.clusters.top300.genes.gmt")
mygenes <- read.table("spearman_coexpression_results.tsv",header=T)

for(gene in levels(as.factor(mygenes$"gene1"))){
	mygene2 <- mygenes[mygenes$"gene1"==gene,c(2,3)]
	print(dim(mygene2))
	mygene2_sort <- mygene2 %>% arrange(desc(r))
	geneList <- mygene2_sort$r
	names(geneList) <- gsub("\\.[0-9][0-9]*$","",mygene2_sort$gene2)
	GSEA_result <- GSEA(geneList,
    TERM2GENE = custom_gmt,
    pAdjustMethod = "BH",
	pvalueCutoff = 1,
	nPermSimple = 10000,
	eps=0)
	write.table(as.data.frame(GSEA_result),file=paste0(gene,".pearson.GSEA.8.clusters"),row.names=F,col.names=T,sep="\t",quote=F)
}

