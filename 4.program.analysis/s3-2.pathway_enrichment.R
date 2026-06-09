library(clusterProfiler)
library(org.Hs.eg.db)
argv <- commandArgs(TRUE)
if(length(argv) < 1) {
  stop("Please provide two arguments: input gene data file and output file path")
}
genes <- read.table(argv[1],header=F)
genes_selected <- as.character(genes[,1])

universe <- read.table("example_data/all.gene.txt",header=F)
universe <- as.character(universe[,1])
GO <- enrichGO(gene = genes_selected,
         OrgDb = 'org.Hs.eg.db',
         keyType = "ENSEMBL",
         ont = "BP",
         pAdjustMethod = "BH",
	 universe = universe,
         pvalueCutoff = 1,
	 qvalueCutoff = 1
)
print(head(GO))
GO_filtered <- GO[, c('ID','Description', 'GeneRatio', 'BgRatio', 'pvalue', 'p.adjust','geneID')]
id_mapping <- bitr(universe, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
ensembl2symbol <- setNames(id_mapping$SYMBOL, id_mapping$ENSEMBL)
convert_to_symbol <- function(ensembl_list) {
	ensembl_ids <- unlist(strsplit(ensembl_list, "/"))
	symbols <- ensembl2symbol[ensembl_ids]
	symbols <- symbols[!is.na(symbols)]
	paste(symbols, collapse = "/")
}
GO_filtered$geneID <- sapply(GO_filtered$geneID, convert_to_symbol)
write.table(GO_filtered,file=paste(argv[1],".GOBP.significant.pathway.txt",sep=""),row.names=F,col.names=T,sep="\t",quote=F)
