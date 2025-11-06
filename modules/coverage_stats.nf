process MAKE_COVERAGE_STATS {
    tag "$sample_id"
    publishDir "${params.outdir}/10_cov", mode:'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
         path("${sample_id}.coverage.txt"), emit: coverage_txt

    script:
    """
    mosdepth --by 100000 ${sample_id} ${bam}

    # summarize mean depth, % genome >=1x, >=5x, etc.
    mosdepth --thresholds 1,5,10 ${sample_id} ${bam}

    # collect into one txt
    echo "sample\tstat\tvalue" > ${sample_id}.coverage.txt
    echo "${sample_id}\tmean_depth\t\$(grep -w total ${sample_id}.mosdepth.summary.txt | cut -f4)" >> ${sample_id}.coverage.txt
    """
}

