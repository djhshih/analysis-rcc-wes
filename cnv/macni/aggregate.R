library(io)

sample_list <- gsub("_macni_ediv0.rds", "", list.files("out/", pattern = "_macni_ediv0.rds"))

# aggregate macni result 
result_params <- lapply(sample_list, function(sample){
	fit.ediv0 <- readRDS(paste0("out/", sample, "_macni_ediv0.rds"))
	fit.ediv30 <- readRDS(paste0("out/", sample, "_macni_ediv30.rds"))
	ediv0.df <- with(fit.ediv0, data.frame(sample_id = sample, gamma, omega, psi, ploidy, nt_mode, ediv, wgd, ediv_wt = 0))
	ediv30.df <- with(fit.ediv30, data.frame(sample_id = sample, gamma, omega, psi, ploidy, nt_mode, ediv, wgd, ediv_wt = 30))
	rbind(ediv0.df, ediv30.df)
	}
)

macni_params <- do.call(rbind, result_params)

qwrite(macni_params, "rcc-cna_macni_params.tsv")

