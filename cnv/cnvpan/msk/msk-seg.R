# Prepare seg files for subsets of the merged MSK cohort

library(io)

pheno <- qread("../../../cbioportal/msk_all_2021/data_clinical_sample.tsv")
in.fn <- as.filename("msk-all-2021_hg38.seg");
out.fn <- filename(in.fn, date=NA);
out.fn$tag <- NULL;

seg <- qread(in.fn);

# ---

samples.prim <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary" & pheno$CANCER_TYPE == "Renal Cell Carcinoma"];
seg.prim <- seg[seg$sample %in% samples.prim, ];
print(length(samples.prim))
qwrite(seg.prim, insert(out.fn, c("rcc", "prim")));

idx.met <- pheno$SAMPLE_TYPE == "Metastasis" &
	! pheno$METASTATIC_SITE %in% c("Brain", "Not available") & 
	pheno$CANCER_TYPE == "Renal Cell Carcinoma";
samples.met <- pheno$SAMPLE_ID[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("rcc", "ecmet")));

idx.bmet <- pheno$SAMPLE_TYPE == "Metastasis" &
	pheno$METASTATIC_SITE == "Brain" & 
	pheno$CANCER_TYPE == "Renal Cell Carcinoma";
samples.bmet <- pheno$SAMPLE_ID[idx.bmet];
print(length(samples.bmet))
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, insert(out.fn, c("rcc", "bmet")));

# ---

samples.prim <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary" & pheno$CANCER_TYPE != "Renal Cell Carcinoma"];
seg.prim <- seg[seg$sample %in% samples.prim, ];
print(length(samples.prim))
qwrite(seg.prim, insert(out.fn, c("non-rcc", "prim")));

idx.met <- pheno$SAMPLE_TYPE == "Metastasis" &
	! pheno$METASTATIC_SITE %in% c("Brain", "Not available") & 
	pheno$CANCER_TYPE != "Renal Cell Carcinoma";
samples.met <- pheno$SAMPLE_ID[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("non-rcc", "ecmet")));

idx.bmet <- pheno$SAMPLE_TYPE == "Metastasis" &
	pheno$METASTATIC_SITE == "Brain" & 
	pheno$CANCER_TYPE != "Renal Cell Carcinoma";
samples.bmet <- pheno$SAMPLE_ID[idx.bmet];
print(length(samples.bmet))
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, insert(out.fn, c("non-rcc", "bmet")));

# ---

samples.prim <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary"];
seg.prim <- seg[seg$sample %in% samples.prim, ];
print(length(samples.prim))
qwrite(seg.prim, insert(out.fn, c("prim")));

idx.met <- pheno$SAMPLE_TYPE == "Metastasis" &
	! pheno$METASTATIC_SITE %in% c("Brain", "Not available");
samples.met <- pheno$SAMPLE_ID[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("ecmet")));

idx.bmet <- pheno$SAMPLE_TYPE == "Metastasis" &
	pheno$METASTATIC_SITE == "Brain";
samples.bmet <- pheno$SAMPLE_ID[idx.bmet];
print(length(samples.bmet))
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, insert(out.fn, c("bmet")));
