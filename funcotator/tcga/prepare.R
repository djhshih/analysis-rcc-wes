library(io)

pheno <- qread("../../cbioportal/kirc_tcga_pan_can_atlas_2018/data_clinical_sample.txt", type="tsv", comment="", skip=4);
mut <- qread("../../cbioportal/kirc_tcga_pan_can_atlas_2018/data_mutations.txt", type="tsv");

samples <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary" & pheno$CANCER_TYPE == "Renal Clear Cell Carcinoma"];

mut.sel <- mut[mut$Tumor_Sample_Barcode %in% samples, ];

qwrite(mut.sel, "tcga-kirc-2018.maf.pq");

