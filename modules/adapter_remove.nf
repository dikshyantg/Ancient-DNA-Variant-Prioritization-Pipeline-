process ADAPTER_REMOVE 
{
    tag "$sample_id"
    publishDir "${params.outdir}/02_adapterremoval", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id),
         path("${sample_id}.trim.R1.fastq.gz"),
         path("${sample_id}.trim.R2.fastq.gz"), emit: trimmed_r1r2

    script:
    """
    AdapterRemoval \
        --file1 ${r1} \
        --file2 ${r2} \
        --basename ${sample_id}.trim \
        --trimns --trimqualities \
        --minlength 25 \
        --gzip
    """
}

