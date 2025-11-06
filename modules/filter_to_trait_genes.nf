process FILTER_TO_TRAIT_GENES {
    tag "$sample_id"
    publishDir "${params.outdir}/13_trait_genes", mode: 'copy'

    input:
    tuple val(sample_id), 
          path(unicorn_unique_vcf)  // from UNICORN_UNIQUE_FROM_POP
          
    // bed of gene intervals of interest; same for all samples
    path params.hair_genes_bed

    output:
    tuple val(sample_id),
         path("${sample_id}.trait_genes.vcf.gz"),
         path("${sample_id}.trait_genes.vcf.gz.tbi"), \
         emit: trait_gene_variants

    script:
    """
    set -euo pipefail

    # Extract variants in the regions defined by hair_genes.bed
    bcftools view \\
        -R ${params.hair_genes_bed} \\
        ${unicorn_unique_vcf} \\
        -Oz -o ${sample_id}.trait_genes.vcf.gz

    bcftools index ${sample_id}.trait_genes.vcf.gz
    """
}

