task vcf_mask_variants {
	File vcf
	File mask_vcf
	File mask_vcf_index
	String sample_id
	String? mask_name = "artifact"

	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		gatk VariantFiltration \
		-V ${vcf} \
		--invalidate-previous-filters false \
		--mask ${mask_vcf} \
		--mask-name ${mask_name} \
		-O ${sample_id}_masked.vcf
	>>>
	
	output {
		File masked_vcf = "${sample_id}_masked.vcf"
		File masked_vcf_index = "${sample_id}_masked.vcf.idx"
	}
	
	runtime {
		docker: "broadinstitute/gatk:4.2.2.0"
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}

}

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


workflow vcf_rm_variants {
	String sample_id
	File vcf
	File rm_vcf

	call vcf_mask_variants {
		input:
			sample_id = sample_id,
			vcf = vcf,
			mask_vcf = rm_vcf
	}

	call vcf_select_variants {
		input:
			sample_id = sample_id,
			vcf = vcf_mask_variants.masked_vcf,
			vcf_index = vcf_mask_variants.masked_vcf_index
	}
	
	output {
		File selected_vcf = vcf_select_variants.selected_vcf
		File selected_vcf_index = vcf_select_variants.selected_vcf_index
	}
}
