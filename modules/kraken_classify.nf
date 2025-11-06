process KRAKEN_CLASSIFY 
{
    tag "$sample_id"
    publishDir "${params.outdir}/04_kraken2", mode: 'copy'

    input:
    tuple val(sample_id), path(fq)

    output:
    tuple val(sample_id),
         path("${sample_id}.kraken.report.txt"), emit: class_report
    tuple val(sample_id),
         path("${sample_id}.kraken.reads.txt"), emit: read_class

    script:
    """
    kraken2 \
      --db ${params.kraken_db} \
      --threads ${task.cpus} \
      --report ${sample_id}.kraken.report.txt \
      --output ${sample_id}.kraken.reads.txt \
      --gzip-compressed \
      ${fq}
    """
}
