process QC_FASTP
 {
    tag "$sample_id"
    publishDir "${params.outdir}/01_fastp", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id),
         path("${sample_id}.clean_R1.fastq.gz"),
         path("${sample_id}.clean_R2.fastq.gz") ,
         emit: clean_fastq

    path "${sample_id}.fastp.json" ,
         emit: fastp_json

    path "${sample_id}.fastp.html" , emit: fastp_html

    script:
    """
    fastp \
        --in1 ${r1} --in2 ${r2} \
        --out1 ${sample_id}.clean_R1.fastq.gz \
        --out2 ${sample_id}.clean_R2.fastq.gz \
        --detect_adapter_for_pe \
        --qualified_quality_phred 30 \
        --length_required 30 \
        --json ${sample_id}.fastp.json \
        --html ${sample_id}.fastp.html \
        --thread ${task.cpus}
    """
}
