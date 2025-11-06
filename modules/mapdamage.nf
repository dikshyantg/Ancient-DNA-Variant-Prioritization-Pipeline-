process MAPDAMAGE {
    tag "$sample_id"
    publishDir "${params.outdir}/08_mapdamage", mode:'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
         path("${sample_id}.mapdamage.json"), emit: damage_json

    script:
    """
    mapDamage \
        --bam ${bam} \
        --reference ${params.ref_fasta} \
        --rescale \
        --logfile ${sample_id}.mapdamage.log \
        --outdir mapdamage_${sample_id}

    # collect summary
    cp mapdamage_${sample_id}/results.json ${sample_id}.mapdamage.json
    """
}

