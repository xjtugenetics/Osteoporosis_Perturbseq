#!/bin/bash
gene_file="example_data/all.gene.txt"
bone_pathway_file="example_data/bone_relevent_GO-BP_pathway.txt"
i=25

#Step1
python3 s3-1.top_gene.py example_data/batchcorrect.gene_spectra_score.k_${i}.dt_0_2.txt "$gene_file" cluster
echo 'complete step1'
#Step2
find cluster -type f | while read -r file; do
   rel_path="${file#cluster/}"
   Rscript s3-2.pathway_enrichment.R cluster/$rel_path
done
echo 'complete step2'
#Step3
python3 s3-3.significant_pathway.py ${i} cluster
echo 'complete step3'
#Step4
python3 s3-4.bone_relevant_pathway.py ${i} "$bone_pathway_file" cluster
echo 'complete all'
