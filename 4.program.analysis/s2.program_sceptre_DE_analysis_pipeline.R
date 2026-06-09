library(sceptre)
library(dplyr)
library(cowplot)

##Step1::import data
#1.1::import from 10x Cell Ranger
grna_target_data_frame <- read.table("example.data/screening.82snp.grna_target_data_frame.ENSG.txt",header=T) #82snp
gene_position_data_frame_grch37 <- read.table("example.data/k25_gene_position_data_frame_grch37",header=T)
directories="output_matrix"
sceptre_object_highmoi <- import_data_from_cellranger(directories=directories,moi="high",grna_target_data_frame=grna_target_data_frame)
barcodes_path <- "output_matrix/barcodes.tsv.gz"
barcodes <- read.table(barcodes_path, header = FALSE)
extract_batch <- function(barcode) {
  match_result <- gregexpr("\\d+$", barcode)
  if (match_result[[1]][1] != -1) {
    return(as.numeric(substr(barcode, match_result[[1]][1], nchar(barcode))))
  } else {
    return(NA)
  }
}
batch <- sapply(barcodes$V1, extract_batch)
sceptre_object_highmoi@covariate_data_frame$batch <- batch
covariate_file <- "example.data/covariate.matrix.txt"
covariate <- read.table(covariate_file, header = TRUE, sep = "\t",
			stringsAsFactors = FALSE, check.names = FALSE,
			row.names = 1)
sceptre_object_highmoi@covariate_data_frame$response_n_nonzero <- exp(covariate$log_response_n_nonzero)
sceptre_object_highmoi@covariate_data_frame$response_n_umis <- exp(covariate$log_response_n_umis)
sceptre_object_highmoi@covariate_data_frame$grna_n_nonzero <- exp(covariate$log_grna_n_nonzero)
sceptre_object_highmoi@covariate_data_frame$grna_n_umis <- exp(covariate$log_grna_n_umis)
sceptre_object_highmoi@covariate_data_frame$response_p_mito <- covariate$response_p_mito

##Step2:set parameters
#2.1::set positive control
positive_control_pairs_highmoi <- construct_positive_control_pairs(sceptre_object = sceptre_object_highmoi)
print(paste(nrow(positive_control_pairs_highmoi)," positive control pairs!!",sep=""))

#2.2::set discovery pairs
discovery_pairs_highmoi_trans <- construct_trans_pairs(sceptre_object = sceptre_object_highmoi,positive_control_pairs = positive_control_pairs_highmoi,pairs_to_exclude = "pc_pairs")
print(paste(nrow(discovery_pairs_highmoi_trans)," trans-discovery pairs for test!!",sep=""))

#2.3::set all parameters
print(head(sceptre_object_highmoi@covariate_data_frame))
sceptre_object_highmoi <- set_analysis_parameters(sceptre_object = sceptre_object_highmoi,
                                                  discovery_pairs = discovery_pairs_highmoi_trans,
                                                  positive_control_pairs=positive_control_pairs_highmoi,side="both",
                                                  grna_integration_strategy="singleton",control_group="complement",
                                                  formula(~log(response_n_nonzero)+ log(grna_n_nonzero) + log(response_n_umis)+ log(grna_n_umis) + response_p_mito + batch),
                                                  resampling_mechanism="crt",resampling_approximation = "skew_normal",
                                                  multiple_testing_method="BH",multiple_testing_alpha=0.05) 
print(head(sceptre_object_highmoi@covariate_matrix))

#2.4::visualize the gRNA count distributions
pdf(paste("singleton.strict.","QC.plot_k25_singleton_82snp_fdr0.1.batch.pdf",sep=""),width=10,height=7,family="GB1")
plot_grna_count_distributions(sceptre_object = sceptre_object_highmoi,n_grnas_to_plot = 9)

#2.5::Assign gRNAs to cells
sceptre_object_highmoi_mixture <- assign_grnas(sceptre_object=sceptre_object_highmoi,method = "thresholding",threshold = 5,parallel = TRUE) 
print(sceptre_object_highmoi_mixture)

##Step3:Cellwise & Pairwise QC
sceptre_object_highmoi_mixture <- run_qc(sceptre_object = sceptre_object_highmoi_mixture,n_nonzero_trt_thresh = 7L, n_nonzero_cntrl_thresh = 7L)
plot(sceptre_object_highmoi_mixture)
print(sceptre_object_highmoi_mixture)
grna_assignment_matrix <- get_grna_assignments(sceptre_object = sceptre_object_highmoi_mixture)
class(grna_assignment_matrix)
dim(grna_assignment_matrix)
if (is.null(colnames(grna_assignment_matrix))) {
  cat("The column names of grna_assignment_matrix are missing, setting default column names...\n")
  colnames(grna_assignment_matrix) <- paste0("cell_", 1:ncol(grna_assignment_matrix))
} else {
  cat("The column names of grna_assignment_matrix already exist, column name count: ", length(colnames(grna_assignment_matrix)), "\n")
}

#Step4:Running the calibration check (negative control)
write.table(sceptre_object_highmoi@covariate_matrix,file="covariate.matrix",quote=F,row.names=T,col.names=T,sep="\t")
sceptre_object_highmoi_mixture <- run_calibration_check(sceptre_object = sceptre_object_highmoi_mixture,parallel = TRUE)
plot(sceptre_object_highmoi_mixture)
summary(sceptre_object_highmoi_mixture)
calibration_result <- get_result(sceptre_object = sceptre_object_highmoi_mixture,analysis = "run_calibration_check")
head(calibration_result)
write.table(calibration_result,file="Negative.controls.SCEPTRE.DE.analysisis_k25_singleton_82snp.fdr0.1.batch.output",row.names=F,col.names=T,sep="\t",quote=F)

#Step6:Runing trans_discovery pairs test!
sceptre_object_highmoi_mixture <- run_discovery_analysis(sceptre_object = sceptre_object_highmoi_mixture,parallel = TRUE)
discovery_result <- get_result(sceptre_object = sceptre_object_highmoi_mixture,analysis = "run_discovery_analysis")
print(table(discovery_result$significant))
write.table(discovery_result,file="SCEPTRE.DE.analysisis.singleton_sgRNA.FDR0.1_k25_82snp.batch.output",row.names=F,col.names=T,sep="\t",quote=F)
dev.off()
