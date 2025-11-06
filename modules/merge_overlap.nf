process MERGE_OVERLAP 
{
    tag "$sample_id"
    publishDir "${params.outdir}/03_merged", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id),
         path("${sample_id}.merged.fastq.gz"), emit: merged_fastq

    script:
    """
    AdapterRemoval \
        --file1 ${r1} \
        --file2 ${r2} \
        --basename ${sample_id}.overlap \
        --collapse \
        --minlength 25 \
        --gzip

    mv ${sample_id}.overlap.collapsed.gz ${sample_id}.merged.fastq.gz
    """
}

