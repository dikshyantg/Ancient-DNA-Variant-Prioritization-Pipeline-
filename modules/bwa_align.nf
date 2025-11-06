process BWA_ALIGN {
    tag "$sample_id"
    publishDir "${params.outdir}/06_align", mode:'copy'

    input:
    tuple val(sample_id), path(fq)

    output:
    tuple val(sample_id),
         path("${sample_id}.raw.bam"), emit: bam

    script:
    """
    # index should already exist: bwa index refs/mustang_reference.fa
    bwa mem -t ${task.cpus} ${params.ref_fasta} ${fq} \
      | samtools view -bS - \
      | samtools sort -@ ${task.cpus} -o ${sample_id}.raw.bam -

    samtools index ${sample_id}.raw.bam
    """
}

