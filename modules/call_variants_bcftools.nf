process CALL_VARIANTS_BCFTOOLS {
    tag "$sample_id"
    publishDir "${params.outdir}/09_variants", mode:'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
         path("${sample_id}.filtered.vcf.gz"), emit: vcf

    script:
    """
    # mpileup -> bcf -> vcf
    bcftools mpileup \
        --threads ${task.cpus} \
        --fasta-ref ${params.ref_fasta} \
        --min-BQ ${params.min_baseq} \
        --max-depth ${params.max_depth} \
        ${bam} \
    | bcftools call \
        --threads ${task.cpus} \
        --ploidy 2 \
        --mv -Ov \
    | bcftools filter \
        -e 'DP<${params.min_depth} || DP>${params.max_depth}' \
        -Oz \
        -o ${sample_id}.filtered.vcf.gz

    bcftools index ${sample_id}.filtered.vcf.gz
    """
}

