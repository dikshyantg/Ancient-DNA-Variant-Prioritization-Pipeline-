process FILTER_CALLABLE_REGIONS 
{
    tag "$sample_id"
    publishDir "${params.outdir}/07b_callable", mode:'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
         path("${sample_id}.callable.bam"),
         path("${sample_id}.callable.bam.bai"), emit: callable_bam

    script:
    """
    # Intersect BAM with callable + autosomes masks
    # Strategy: convert BAM -> BED, intersect, pull read names, then subset BAM.

    # 1. bam to BED (read-level alignments)
    bedtools bamtobed -i ${bam} > ${sample_id}.all_reads.bed

    # 2. Keep only alignments in callable AND autosomes
    bedtools intersect -u \
        -a ${sample_id}.all_reads.bed \
        -b ${params.callable_bed} \
    | bedtools intersect -u \
        -a - \
        -b ${params.autosomes_bed} \
        > ${sample_id}.callable_reads.bed

    # 3. Extract read IDs that survived
    cut -f4 ${sample_id}.callable_reads.bed | sort | uniq > ${sample_id}.keep_ids.txt

    # 4. Subset BAM to these read IDs
    samtools view -@ ${task.cpus} -N ${sample_id}.keep_ids.txt -b ${bam} \
      | samtools sort -@ ${task.cpus} -o ${sample_id}.callable.bam -

    samtools index ${sample_id}.callable.bam
    """
}

