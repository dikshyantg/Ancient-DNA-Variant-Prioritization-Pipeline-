process FUNCTIONAL_PRIORITIZATION {
    tag "$sample_id"
    publishDir "${params.outdir}/14_functional_prioritization", mode: 'copy'

    input:
    tuple val(sample_id),
          path(trait_vcf),
          path(trait_vcf_tbi)
    //path params.kegg_map_table
    //path params.ortholog_map_table

    output:
    tuple val(sample_id),
         path("${sample_id}.functional_annotated.vcf.gz"),
         path("${sample_id}.functional_annotated.vcf.gz.tbi"),
         path("${sample_id}.functional_prioritized.tsv"), \
         emit: functional_hits

    script:
    """
    set -euo pipefail

    echo ">>> Functional prioritization for sample: ${sample_id}"
    echo "    KEGG/EggNOG mapping table: ${params.kegg_map_table}"
    echo "    Ortholog/phenotype table: ${params.ortholog_map_table}"

    # 1. Annotate variants with functional predictions (SIFT / PolyPhen)
    vep \\
        --input_file ${trait_vcf} \\
        --output_file ${sample_id}.vep.vcf \\
        --vcf \\
        --offline \\
        --species ${params.vep_species_cache} \\
        --sift b \\
        --polyphen b \\
        --force_overwrite \\
        --everything

    bgzip -c ${sample_id}.vep.vcf > ${sample_id}.functional_annotated.vcf.gz
    bcftools index ${sample_id}.functional_annotated.vcf.gz

    # 2. Extract core fields from annotated VCF into tabular form
    # We pull CHROM POS REF ALT and CSQ (vep annotation blob)
    bcftools query \\
        -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/CSQ\\n' \\
        ${sample_id}.functional_annotated.vcf.gz \\
        > ${sample_id}.functional_raw.tsv

    # 3. Parse CSQ: take first transcript annotation per variant and extract useful pieces.
    # CSQ (VEP default): Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|...|SIFT|PolyPhen|...
    # We'll assume SYMBOL=f[4], Consequence=f[2], SIFT=f[10], PolyPhen=f[11].
    awk 'BEGIN {
            FS="\\t"; OFS="\\t";
            print "CHROM","POS","REF","ALT","GENE","CONSEQUENCE","SIFT","POLYPHEN";
         }
         {
            chrom=\$1; pos=\$2; ref=\$3; alt=\$4; csq=\$5;
            split(csq, alltrans, ",");
            split(alltrans[1], f, "|");

            gene        = f[4];
            consequence = f[2];
            sift        = f[10];
            polyphen    = f[11];

            print chrom,pos,ref,alt,gene,consequence,sift,polyphen;
         }' ${sample_id}.functional_raw.tsv > ${sample_id}.functional_core.tsv

    # 4. Load pathway annotations into an awk map: pathway[GENE] = "PATHWAY\\tDESCRIPTION"
    # gene_to_pathway.tsv is expected to be:
    # GENE<TAB>PATHWAY<TAB>DESCRIPTION
    awk 'BEGIN{FS="\\t";OFS="\\t"}
         NR>1 { key=\$1; val=\$2"\\t"\$3; pathway[key]=val }
         END {
            for (g in pathway) {
                print g, pathway[g]
            }
         }' ${params.kegg_map_table} > kegg.map

    # 5. Load ortholog phenotypes into a map: pheno[GENE] = PHENOTYPE
    # gene_to_ortholog_phenotype.tsv:
    # GENE<TAB>ORTHO_PHENO
    awk 'BEGIN{FS="\\t";OFS="\\t"}
         NR>1 { pheno[\$1]=\$2 }
         END {
            for (g in pheno) {
                print g, pheno[g]
            }
         }' ${params.ortholog_map_table} > ortho.map

    # 6. Merge functional_core.tsv with both maps.
    # We will:
    #  - read kegg.map and ortho.map into associative arrays
    #  - then print final table with pathway + phenotype columns
    awk 'BEGIN{
            FS="\\t";OFS="\\t";
        }
        FNR==NR {
            # read kegg.map
            g=\$1;
            kegg_pathway[g]=\$2;
            kegg_desc[g]=\$3;
            next
        }
        NR==FNR+FNR {
            # read ortho.map (second file)
            g=\$1;
            ortho[g]=\$2;
            next
        }
        {
            # now process functional_core.tsv
            if (FNR==1 && NR>FNR) {
                # header for final table
                print "CHROM","POS","REF","ALT","GENE","CONSEQUENCE","SIFT","POLYPHEN","PATHWAY","PATHWAY_DESC","PHENOTYPE_SUPPORT";
                next
            }

            gene=\$5;

            p    = (gene in kegg_pathway ? kegg_pathway[gene] : "NA");
            pdes = (gene in kegg_desc    ? kegg_desc[gene]    : "NA");
            ph   = (gene in ortho        ? ortho[gene]        : "NA");

            print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,p,pdes,ph;
        }
        ' kegg.map ortho.map ${sample_id}.functional_core.tsv > ${sample_id}.functional_prioritized.tsv
    """
}
