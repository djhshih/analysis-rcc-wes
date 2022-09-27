task vcf_select_variants {
	File vcf
	File vcf_index    # implicitly required
	String sample_id

	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		gatk SelectVariants \
		-V ${vcf} \
		--exclude-filtered \
		-O ${sample_id}_selected.vcf
	>>>
	
	output {
		File selected_vcf = "${sample_id}_selected.vcf"
		File selected_vcf_index = "${sample_id}_selected.vcf.idx"
	}
	
	runtime {
		docker: "broadinstitute/gatk:4.2.2.0"
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}

}


workflow vcf_rm_filtered {
	String sample_id
	File vcf
	File vcf_index

	call vcf_select_variants {
		input:
			sample_id = sample_id,
			vcf = vcf,
			vcf_index = vcf_index
	}
	
	output {
		File selected_vcf = vcf_select_variants.selected_vcf
		File selected_vcf_index = vcf_select_variants.selected_vcf_index
	}
}
