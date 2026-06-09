library("BSgenome.Hsapiens.UCSC.hg19")
library("MotifDb")
library("motifbreakR")
library("BiocParallel")
parallel_param <- MulticoreParam(workers = 4)

snps.mb.frombed <- snps.from.file(file = "82.allele.biased.Epromoter.SNPs.bed",search.genome = BSgenome.Hsapiens.UCSC.hg19,format = "bed")
results <- motifbreakR(snpList = snps.mb.frombed, filterp = TRUE,pwmList = subset(MotifDb, mcols(MotifDb)$dataSource == "jaspar2024" & mcols(MotifDb)$organism == "Hsapiens"),threshold = 1e-4, method = "default",BPPARAM = parallel_param)
df <- as.data.frame(mcols(results))
for(col in names(df)) {
	if(is.list(df[[col]])) {
		df[[col]] <- sapply(df[[col]], function(x) {
			if(length(x)==0) NA
			else paste(as.character(x), collapse = ",")
		})
  }
}

write.table(df, file = "82.allele.biased.Epromoter.SNPs.output", row.names=F,col.names=T,sep="\t",quote=F)
