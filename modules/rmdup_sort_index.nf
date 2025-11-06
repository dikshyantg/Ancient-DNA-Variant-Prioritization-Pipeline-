process REMOVE_DUPES_SORT_INDEX 
{
    tag "$sample_id"
    publishDir "${params.outdir}/07_dedup", mode:'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id),
         path("${sample_id}.dedup.bam"),
         path("${sample_id}.dedup.bam.bai"), emit:dedup_bam

    script:
    """
    picard MarkDuplicates \
        I=${bam} \
        O=${sample_id}.tmp.dedup.bam \
        M=${sample_id}.dup_metrics.txt \
        REMOVE_DUPLICATES=true

    samtools view -b -q ${params.min_mapq} ${sample_id}.tmp.dedup.bam \
      | samtools sort -@ ${task.cpus} -o ${sample_id}.dedup.bam -

    samtools index ${sample_id}.dedup.bam

    rm ${sample_id}.tmp.dedup.bam
    """
}

