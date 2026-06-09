library(sceptre)
library(dplyr)
library(cowplot)
library(ggplot2)
library(Matrix)
library(scran)

##Step1::import data
grna_target_data_frame <- read.table("example.data/screening.grna_target_data_frame.ENSG",header=T)
gene_position_data_frame_grch37 <- read.table("example.data/gene_position_data_frame_grch37",header=T)
directories="example.data/feature_matrix"
sceptre_object_highmoi <- import_data_from_cellranger(directories=directories,moi="high",grna_target_data_frame=grna_target_data_frame)
barcodes_path <- "example.data/feature_matrix/barcodes.tsv.gz"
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

##Step2:set parameters
#2.1::set positive control
positive_control_pairs_highmoi <- construct_positive_control_pairs(sceptre_object = sceptre_object_highmoi)
print(paste(nrow(positive_control_pairs_highmoi)," positive control pairs!!",sep=""))

#2.2::set discovery pairs (cis)
discovery_pairs_highmoi <- construct_cis_pairs(sceptre_object = sceptre_object_highmoi,positive_control_pairs = positive_control_pairs_highmoi,distance_threshold = 5e5,response_position_data_frame=gene_position_data_frame_grch37)
print(paste(nrow(discovery_pairs_highmoi)," cis-discovery pairs for test!!",sep=""))

#2.3::set all parameters
print(head(sceptre_object_highmoi@covariate_data_frame))
sceptre_object_highmoi <- set_analysis_parameters(sceptre_object = sceptre_object_highmoi,discovery_pairs = discovery_pairs_highmoi,positive_control_pairs=positive_control_pairs_highmoi,side="left",grna_integration_strategy="singleton",control_group="complement",formula(~ log(response_n_nonzero) + log(response_n_umis) + log(grna_n_nonzero) + log(grna_n_umis) + response_p_mito + batch),resampling_mechanism="crt",resampling_approximation = "skew_normal",multiple_testing_method="BH",multiple_testing_alpha=0.1) 

#2.4::visualize the gRNA count distributions
pdf(paste("singleton.strict.","QC.plot.pdf",sep=""),width=10,height=7,family="GB1")
plot_grna_count_distributions(sceptre_object = sceptre_object_highmoi,n_grnas_to_plot = 9)

#2.5::Assign gRNAs to cells
sceptre_object_highmoi_mixture <- assign_grnas(sceptre_object=sceptre_object_highmoi,method = "thresholding",threshold = 5,parallel = TRUE)
print(sceptre_object_highmoi_mixture)

##Step3:Cellwise & Pairwise QC
plot_covariates(sceptre_object_highmoi_mixture, p_mito_threshold = 0.1)
sceptre_object_highmoi_mixture <- run_qc(sceptre_object = sceptre_object_highmoi_mixture,p_mito_threshold = 0.1,n_nonzero_trt_thresh = 7L, n_nonzero_cntrl_thresh = 7L, response_n_umis_range = c(0.01, 0.99),response_n_nonzero_range = c(0.01, 0.99))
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
# Count the number of cells corresponding to each gRNA
gRNAs_per_cell <- colSums(grna_assignment_matrix)
gRNAs_per_cell_df <- data.frame(Cells = colnames(grna_assignment_matrix), gRNAs_per_cell = as.vector(gRNAs_per_cell))
write.table(gRNAs_per_cell_df, file = "r1.gRNAs_per_cell.tsv", sep = "\t", col.names = FALSE, quote = FALSE)
# Count the number of gRNAs corresponding to each cell
cells_per_gRNA <- rowSums(grna_assignment_matrix)
cells_per_gRNA_df <- data.frame(Cells_per_feature = rownames(grna_assignment_matrix), Count = as.vector(cells_per_gRNA))
write.table(cells_per_gRNA_df, file = "r1.cells_per_gRNA.tsv", sep = "\t", col.names = FALSE, quote = FALSE)

#Step4:Running the calibration check (negative control)
write.table(sceptre_object_highmoi@covariate_matrix,file="covariate.matrix",quote=F,row.names=T,col.names=T,sep="\t")
sceptre_object_highmoi_mixture <- run_calibration_check(sceptre_object = sceptre_object_highmoi_mixture,parallel = TRUE)
plot(sceptre_object_highmoi_mixture)
summary(sceptre_object_highmoi_mixture)
calibration_result <- get_result(sceptre_object = sceptre_object_highmoi_mixture,analysis = "run_calibration_check")
head(calibration_result)
write.table(calibration_result,file="Negative.controls.SCEPTRE.DE.analysisis.output",row.names=F,col.names=T,sep="\t",quote=F)

#Step5:power check (positive control!)
sceptre_object_highmoi_mixture <- run_power_check(sceptre_object = sceptre_object_highmoi_mixture,parallel = TRUE)
plot(sceptre_object_highmoi_mixture)
runpower_result <- get_result(sceptre_object = sceptre_object_highmoi_mixture,analysis = "run_power_check")
head(runpower_result)
write.table(runpower_result,file="Positive.controls.SCEPTRE.DE.analysisis.output",row.names=F,col.names=T,sep="\t",quote=F)

#Step6:Runing discovery pairs test!
sceptre_object_highmoi_mixture <- run_discovery_analysis(sceptre_object = sceptre_object_highmoi_mixture,parallel = TRUE)
plot(sceptre_object_highmoi_mixture)
discovery_result <- get_result(sceptre_object = sceptre_object_highmoi_mixture,analysis = "run_discovery_analysis")
head(discovery_result)
print(table(discovery_result$significant))
write.table(discovery_result,file="SCEPTRE.DE.analysisis.singleton.left.strict.output",row.names=F,col.names=T,sep="\t",quote=F)
save(sceptre_object_highmoi_mixture, file = "sceptre_object_highmoi_mixture.RData")
