process UNICORN_UNIQUE_FROM_POP {
    tag "unicorn_vs_mustang_pop"
    publishDir "${params.outdir}/12_unicorn_unique", mode: 'copy'

    input:
    tuple val(sample_id), path(unicorn_vcf)

    output:
    tuple val(sample_id),
         path("unicorn_unique.vcf.gz"),
         path("unicorn_unique.vcf.gz.tbi"),
         path("unicorn_unique_count.txt"), \
         emit: unicorn_unique_out

    script:
    """
    set -euo pipefail

    echo ">>> Using parameters:"
    echo "    Mustang (population) VCF: ${params.mustang_pop_vcf}"
    echo "    Min DP:                   ${params.min_dp_unicorn}"
    echo "    Min QUAL:                 ${params.min_qual_unicorn}"
    echo "    AF threshold:             ${params.af_threshold_mustang}"
    echo ""

    # 1. Filter Mustang population VCF by AF
    bcftools +fill-tags ${params.mustang_pop_vcf} -- -t AF \\
      | bcftools view -i "INFO/AF >= ${params.af_threshold_mustang}" \\
      | bgzip > mustang_common.vcf.gz

    bcftools index mustang_common.vcf.gz

    # 2. Filter Unicorn VCF by DP and QUAL
    bcftools view -i "DP>=${params.min_dp_unicorn} && QUAL>=${params.min_qual_unicorn}" ${unicorn_vcf} \\
      | bgzip > unicorn_filtered.vcf.gz

    bcftools index unicorn_filtered.vcf.gz

    # 3. Subtract common Mustang sites from filtered Unicorn sites
    bcftools isec -C \\
      unicorn_filtered.vcf.gz \\
      mustang_common.vcf.gz \\
      -Oz -o unicorn_unique.vcf.gz

    bcftools index unicorn_unique.vcf.gz

    # 4. Count Unicorn-unique sites
    bcftools view -H unicorn_unique.vcf.gz | wc -l > unicorn_unique_count.txt
    """
}
