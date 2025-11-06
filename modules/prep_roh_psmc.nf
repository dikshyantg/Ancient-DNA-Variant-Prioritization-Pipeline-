process PREP_ROH_PSNC_INPUT {
    tag "$sample_id"
    publishDir "${params.outdir}/11_demography", mode:'copy'

    input:
    tuple val(sample_id), path(vcf_gz)
    tuple val(sample_id2), path(cov_txt)

    when:
    sample_id == sample_id2

    output:
    tuple val(sample_id),
         path("${sample_id}.psmcfa.gz") into compressed_psmc_input

    script:
    """
    # This is a simplification:
    # 1. Extract PASS biallelic SNPs only
    bcftools view -f PASS -m2 -M2 -v snps ${vcf_gz} \
    | bcftools norm -f ${params.ref_fasta} -Oz -o ${sample_id}.biallelic.vcf.gz
    bcftools index ${sample_id}.biallelic.vcf.gz

    # 2. Convert to PSMC fasta-style input
    vcf2psmcfa ${sample_id}.biallelic.vcf.gz > ${sample_id}.psmcfa
    bgzip -f ${sample_id}.psmcfa
    """
}

