process FILTER_HOST_READS {
    tag "$sample_id"
    publishDir "${params.outdir}/05_hostreads", mode: 'copy'

    input:
    tuple val(sample_id), path(fq)
    tuple val(sample_id2), path(reads) //path(report),
 
    when:
    sample_id == sample_id2

    output:
    tuple val(sample_id),
         path("${sample_id}.hostonly.fastq.gz") , emit: clean_fastq

    script:
    """
    # 1. Get list of read IDs whose classification line matches Equeus/Horse/Mustang
    awk -v pat='${params.keep_taxa_regex}' '
        \$0 ~ pat {print \$2}
    ' ${reads} | sort | uniq > keep_ids.txt

    # 2. Subselect FASTQ
    seqtk subseq ${fq} keep_ids.txt | gzip > ${sample_id}.hostonly.fastq.gz
    """
}

