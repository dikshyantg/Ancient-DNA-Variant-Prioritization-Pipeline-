nextflow.enable.dsl=2

include { QC_FASTP                 } from './modules/qc_fastp'
include { ADAPTER_REMOVE           } from './modules/adapter_remove'
include { MERGE_OVERLAP            } from './modules/merge_overlap'
include { KRAKEN_CLASSIFY          } from './modules/kraken_classify'
include { FILTER_HOST_READS        } from './modules/filter_host_reads'
include { BWA_ALIGN                } from './modules/bwa_align'
include { MAPDAMAGE                } from './modules/mapdamage'
include { REMOVE_DUPES_SORT_INDEX  } from './modules/rmdup_sort_index'
include { FILTER_CALLABLE_REGIONS  } from './modules/filter_callable_regions'
include { CALL_VARIANTS_BCFTOOLS   } from './modules/call_variants_bcftools'
include { MAKE_COVERAGE_STATS      } from './modules/coverage_stats'
include { UNICORN_UNIQUE_FROM_POP  } from './modules/Unicorn_unique_from_pop'
include { FILTER_TO_TRAIT_GENES    } from './modules/filter_to_trait_genes'
include { FUNCTIONAL_PRIORITIZATION } from './modules/functional_prioritization'
workflow {

    /*
    INPUT
    params.samplesheet is a CSV:
    sample_id,fastq_r1,fastq_r2
    unicorn,data/m1_R1.fastq.gz,data/m1_R2.fastq.gz
    unicorn,data/m2_R1.fastq.gz,data/m2_R2.fastq.gz
    */

    Channel
        .fromPath(params.samplesheet)
        .splitCsv(header:true)
        .map { row -> 
            tuple(
                row.sample_id,
                file(row.fastq_r1),
                file(row.fastq_r2)
            )
        }
        .set { READS_CH }

    // 1. Basic QC (fastp)
    QC_OUT = QC_FASTP(READS_CH)

    // 2. Adapter trimming specialized for aDNA (AdapterRemoval2)
    TRIM_OUT = ADAPTER_REMOVE(QC_OUT.clean_fastq)

    // 3. Merge overlapping pairs (common in ultrashort aDNA fragments)
    MERGE_OUT = MERGE_OVERLAP(TRIM_OUT.trimmed_r1r2)

    // 4. Taxonomic classification to estimate contamination
    KRAKEN_OUT = KRAKEN_CLASSIFY(MERGE_OUT.merged_fastq)

    // 5. Filter to keep reads assigned to equus/horse/mustang lineage
    FILTERED_OUT = FILTER_HOST_READS(
        MERGE_OUT.merged_fastq,
        KRAKEN_OUT.read_class                       //KRAKEN_OUT.class_report,
    )

    // 6. Align to host reference (mustang genome) with BWA aln/mem2
    ALIGN_OUT = BWA_ALIGN(FILTERED_OUT.clean_fastq)

    // 7. Remove PCR duplicates, sort, index
    DEDUP_OUT = REMOVE_DUPES_SORT_INDEX(ALIGN_OUT.bam)
    // 8. Identify callable regions
    CALLABLE_OUT = FILTER_CALLABLE_REGIONS(DEDUP_OUT.dedup_bam)
    // 9. Assess & rescale damage patterns (mapDamage2)
    DAMAGE_OUT = MAPDAMAGE(CALLABLE_OUT.callable_bam)

    // 10. Variant calling (bcftools mpileup/call with aDNA-aware filters)
    VAR_OUT      = CALL_VARIANTS_BCFTOOLS(CALLABLE_OUT.callable_bam)


    // 11. Coverage / depth stats
    COV_OUT      = MAKE_COVERAGE_STATS(CALLABLE_OUT.callable_bam)

    // 12. Identify variants unique to unicorn compared to mustang population
    UNICORN_UNIQUE_OUT = UNICORN_UNIQUE_FROM_POP(VAR_OUT)
    
    // 13. Keep only variants in hair/coat genes
   TRAIT_GENE_VARIANTS = FILTER_TO_TRAIT_GENES(MERGE_OUT.merged_fastq, UNICORN_UNIQUE_OUT)

   // 14. Annotate and Prioritize biologically important variants
   FUNCTIONAL_OUT = FUNCTIONAL_PRIORITIZATION(TRAIT_GENE_VARIANTS)

   




    /*
    TERMINAL EMITS
    */
    VAR_OUT.vcf.view                 { it -> "Final VCF: $it" }
    COV_OUT.coverage_txt.view        { it -> "Genome depth stats: $it" }
    DAMAGE_OUT.damage_json.view      { it -> "Damage profile: $it" }
    UNICORN_UNIQUE_OUT.view { it -> "Unicorn unique output: $it" }
    FUNCTIONAL_OUT.view { it ->
    def sid      = it[0]
    def func_vcf = it[1]
    def table    = it[3]
    "Final prioritized variants for ${sid}: ${table}"}
}
