#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/rnavar
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/rnavar
    Website: https://nf-co.re/rnavar
    Slack  : https://nfcore.slack.com/channels/rnavar
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { RNAVAR                           } from './workflows/rnavar'
include { PREPARE_GENOME                   } from './subworkflows/local/prepare_genome'
include { CACHE_DOWNLOAD_ENSEMBLVEP_SNPEFF } from './subworkflows/nf-core/cache_download_ensemblvep_snpeff'
include { UTILS_ANNOTATION_CACHE           } from './subworkflows/nf-core/utils_annotation_cache'
include { PIPELINE_INITIALISATION          } from './subworkflows/local/utils_nfcore_rnavar_pipeline'
include { PIPELINE_COMPLETION              } from './subworkflows/local/utils_nfcore_rnavar_pipeline'

// MULTIQC
include { MULTIQC                          } from './modules/nf-core/multiqc'
include { methodsDescriptionText           } from './subworkflows/local/utils_nfcore_rnavar_pipeline'
include { paramsSummaryMap                 } from 'plugin/nf-schema'
include { softwareVersionsToYAML           } from 'plugin/nf-core-utils'

// tools selections
include { defineToolsList                  } from './subworkflows/local/utils_nfcore_rnavar_pipeline'

// references
include { getGenomeAttribute               } from 'plugin/nf-core-utils'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

params {

    // Params without a default here take it from nextflow.config, which reads them before this block runs

    // ---- Input/output options ----

    // Path to comma-separated file containing information about the samples in the experiment.
    input: String?

    // The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.
    outdir: String?

    // Specify which additional tools RNAvar should use. Values can be 'seq2hla', 'umitools', 'riker', 'bcfann', 'snpeff', 'vep' or 'merge'. If you specify 'merge', the pipeline runs both snpeff and VEP annotation.
    tools: String?

    // Specify which tools RNAvar should skip. Values can be 'baserecalibrator', 'intervallisttools', 'multiqc', 'removeunknownregions' and 'variantfiltration'
    skip_tools: String?

    // Save FastQ files after merging re-sequenced libraries in the results directory.
    save_merged_fastq: Boolean

    // Skip the process of base recalibration steps i.e., GATK BaseRecalibrator and GATK ApplyBQSR.
    skip_baserecalibration: Boolean = false

    // Skip the check of the exon bed
    skip_exon_bed_check: Boolean = false

    // Skip the process of preparing interval lists for the GATK variant calling step
    skip_intervallisttools: Boolean = false

    // Skip MultiQC reports
    skip_multiqc: Boolean = false

    // Skip variant filtering of GATK
    skip_variantfiltration: Boolean = false

    // Specify whether to remove UMIs from the reads with UMI-tools extract. This parameter will be replaced with `--tools umitools` in future release.
    extract_umi: Boolean = false

    // ---- Parameters for preprocessing FASTQ files before alignment using UMI-tools ----

    // UMI pattern to use. Can be either 'string' (default) or 'regex'.
    umitools_extract_method: String = 'string'

    // The UMI barcode pattern to use e.g. 'NNNNNN' indicates that the first 6 nucleotides of the read are from the UMI.
    umitools_bc_pattern: String?

    // The UMI barcode pattern to use if the UMI is located in read 2.
    umitools_bc_pattern2: String?

    // The character that separates the UMI in the read name. Most likely a colon if you skipped the extraction with UMI-tools and used other software.
    umitools_umi_separator: String?

    // ---- Alignment options ----

    // Specifies the alignment algorithm to use.
    aligner: String = 'star'

    // Enable STAR 2-pass mapping mode.
    star_twopass: Boolean = true

    // Do not use GTF file during STAR index building step
    star_ignore_sjdbgtf: Boolean = false

    // Option to limit RAM when sorting BAM file. Value to be specified in bytes. If 0, will be set to the genome index size.
    star_max_memory_bamsort: Integer = 0

    // Specifies the number of genome bins for coordinate-sorting
    star_bins_bamsort: Integer = 50

    // Specifies the maximum number of collapsed junctions
    star_max_collapsed_junc: Integer = 1000000

    // Specifies the maximum intron size
    star_max_intron_size: Integer?

    // Sequencing center information to be added to read group of BAM files.
    seq_center: String?

    // Specify the sequencing platform used
    seq_platform: String = 'illumina'

    // Where possible, save unaligned reads from aligner to the results directory.
    save_unaligned: Boolean

    // Save the intermediate BAM files from the alignment step.
    save_align_intermeds: Boolean

    // Create a CSI index for BAM files instead of the traditional BAI index. This will be required for genomes with larger chromosome sizes.
    bam_csi_index: Boolean = false

    // ---- Postprocessing of alignment ----

    // Specify whether to remove duplicates from the BAM during Picard MarkDuplicates step.
    remove_duplicates: Boolean = false

    // ---- Variant calling ----

    // The minimum phred-scaled confidence threshold at which variants should be called.
    gatk_hc_call_conf: Integer = 20

    // Enable generation of GVCFs by sample additionnaly to the VCFs.
    generate_gvcf: Boolean = false

    // Number of times the gene interval list to be split in order to run GATK haplotype caller in parallel
    gatk_interval_scatter_count: Integer = 25

    // Do not use gene interval file during variant calling
    no_intervals: Boolean = false

    // ---- Variant filtering ----

    // Value to be used for the QualByDepth (QD) filter
    gatk_vf_qd_filter: Float = 2.0

    // Value to be used for the FisherStrand (FS) filter
    gatk_vf_fs_filter: Float = 30.0

    // The window size (in bases) in which to evaluate clustered SNPs.
    gatk_vf_window_size: Integer = 35

    // The number of SNPs which make up a cluster. Must be at least 2.
    gatk_vf_cluster_size: Integer = 3

    // ---- Variant Annotation ----

    // Path to VEP cache.
    vep_cache: String = 's3://annotation-cache/vep_cache/'

    // Force preflight check for local VEP cache download
    vep_cache_preflight_check: Boolean = false

    // Path to snpEff cache.
    snpeff_cache: String = 's3://annotation-cache/snpeff_cache/'

    // Allow usage of fasta file for annotation with VEP
    vep_include_fasta: Boolean = false

    // Enable the use of the VEP dbNSFP plugin.
    vep_dbnsfp: Boolean = false

    // Path to dbNSFP processed file.
    dbnsfp: String?

    // Path to dbNSFP tabix indexed file.
    dbnsfp_tbi: String?

    // Consequence to annotate with
    dbnsfp_consequence: String?

    // Fields to annotate with
    dbnsfp_fields: String = 'rs_dbSNP,HGVSc_VEP,HGVSp_VEP,1000Gp3_EAS_AF,1000Gp3_AMR_AF,LRT_score,GERP++_RS,gnomAD_exomes_AF'

    // Enable the use of the VEP LOFTEE plugin.
    vep_loftee: Boolean = false

    // Should reflect the VEP version used in the container.
    vep_version: String = '116.1-0'

    // Enable the use of the VEP SpliceAI plugin.
    vep_spliceai: Boolean = false

    // Path to spliceai raw scores snv file.
    spliceai_snv: String?

    // Path to spliceai raw scores snv tabix indexed file.
    spliceai_snv_tbi: String?

    // Path to spliceai raw scores indel file.
    spliceai_indel: String?

    // Path to spliceai raw scores indel tabix indexed file.
    spliceai_indel_tbi: String?

    // Enable the use of the VEP SpliceRegion plugin.
    vep_spliceregion: Boolean = false

    // Add an extra custom argument to VEP.
    vep_custom_args: String = '--everything --filter_common --per_gene --total_length --offline --format vcf'

    // The output directory where the cache will be saved. You have to use absolute paths to storage on Cloud infrastructure.
    outdir_cache: String?

    // VEP output-file format.
    vep_out_format: String = 'vcf'

    // A vcf file containing custom annotations to be used with bcftools annotate. Needs to be bgzipped.
    bcftools_annotations: String?

    // Index file for `bcftools_annotations`
    bcftools_annotations_tbi: String?

    // Optional text file with list of columns to use from `bcftools_annotations`, one name per row
    bcftools_columns: String?

    // Text file with the header lines of `bcftools_annotations`
    bcftools_header_lines: String?

    // ---- General reference genome options ----

    // Do not load the iGenomes reference config.
    igenomes_ignore: Boolean

    // The base path to the igenomes reference files
    igenomes_base: String

    // Save built references.
    save_reference: Boolean

    // Download annotation cache.
    download_cache: Boolean = false

    // ---- Reference genome options ----

    // Name of iGenomes reference.
    genome: String = 'GRCh38'

    // Path to FASTA genome file.
    fasta: String?

    // Path to FASTA reference index.
    fasta_fai: String?

    // Path to FASTA dictionary file.
    dict: String?

    // Path to dbsnp file.
    dbsnp: String?

    // Path to dbsnp index.
    dbsnp_tbi: String?

    // Path to BED file containing exon intervals. This will be created from the GTF file if not specified.
    exon_bed: String?

    // Type of feature to parse from annotation file
    feature_type: String = 'exon'

    // Path to GFF3 annotation file.
    gff: String?

    // Path to GTF annotation file.
    gtf: String?

    // Path to known indels file.
    known_indels: String?

    // Path to known indels file index.
    known_indels_tbi: String?

    // Read length
    read_length: Integer = 150

    // snpEff DB version.
    snpeff_db: String?

    // Path to STAR index folder or compressed file (tar.gz)
    star_index: String?

    // VEP cache version.
    vep_cache_version: Integer?

    // VEP genome.
    vep_genome: String?

    // VEP species.
    vep_species: String?

    // ---- Institutional config options ----

    // Git commit id for Institutional configs.
    custom_config_version: String

    // Base directory for Institutional configs.
    custom_config_base: String

    // Institutional config name.
    config_profile_name: String?

    // Institutional config description.
    config_profile_description: String?

    // Institutional config contact information.
    config_profile_contact: String?

    // Institutional config URL link.
    config_profile_url: String?

    // ---- Generic options ----

    // Display version and exit.
    version: Boolean = false

    // Method used to save pipeline results to output directory.
    publish_dir_mode: String

    // Email address for completion summary.
    email: String?

    // Email address for completion summary, only when pipeline fails.
    email_on_fail: String?

    // Send plain-text email instead of HTML.
    plaintext_email: Boolean = false

    // File size limit when attaching MultiQC reports to summary emails.
    max_multiqc_email_size: String = '25.MB'

    // Do not use coloured log outputs.
    monochrome_logs: Boolean

    // Custom config file to supply to MultiQC.
    multiqc_config: Path?

    // Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file
    multiqc_logo: Path?

    // Custom MultiQC yaml file containing HTML including a methods description.
    multiqc_methods_description: Path?

    // MultiQC report title. Printed as page header, used for filename if not otherwise specified.
    multiqc_title: String?

    // Boolean whether to validate parameters against the schema at runtime
    validate_params: Boolean = true

    // Base URL or local path to location of pipeline test dataset files
    modules_testdata_base_path: String

    // Base URL or local path to location of pipeline test dataset files
    pipelines_testdata_base_path: String = 'https://raw.githubusercontent.com/nf-core/test-datasets/rnavar/data/'

    // Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss.
    trace_report_suffix: String

    // Display the help message.
    // Untyped: --help also takes a param name, e.g. --help genome
    help = false

    // Display the full detailed help message.
    help_full: Boolean = false

    // Display hidden parameters in the help message (only works when --help or --help_full are provided).
    show_hidden: Boolean = false

    // ---- Set in config, not in the schema ----

    // Genome references, keyed by --genome, set in config
    genomes: Map = [:]
}

workflow {

    main:
    def dbsnp             = resolveReference('dbsnp')
    def gff               = resolveReference('gff')
    def gtf               = resolveReference('gtf')
    def known_indels      = resolveReference('known_indels')
    def vep_cache_version = resolveReference('vep_cache_version')
    def vep_genome        = resolveReference('vep_genome')
    def vep_species       = resolveReference('vep_species')
    def snpeff_db         = resolveReference('snpeff_db')
    def tools = defineToolsList(
        params.bam_csi_index,
        params.extract_umi,
        params.generate_gvcf,
        params.skip_tools,
        params.tools,
        params.skip_baserecalibration,
        params.skip_exon_bed_check,
        params.skip_intervallisttools,
        params.skip_multiqc,
        params.skip_variantfiltration,
    )

    // SUBWORKFLOW: Run initialisation tasks
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
        params.bam_csi_index,
        dbsnp,
        gff,
        gtf,
        known_indels,
        tools,
        params.umitools_bc_pattern,
    )


    // Download cache
    if (params.download_cache) {
        // Assuming that even if the cache is provided, if the user specify download_cache, rnavar will download the cache
        ensemblvep_info = channel.of([[id: "${vep_cache_version}_${vep_genome}"], vep_genome, vep_species, vep_cache_version])
        snpeff_info = channel.of([[id: "${snpeff_db}"], snpeff_db])
        CACHE_DOWNLOAD_ENSEMBLVEP_SNPEFF(ensemblvep_info, snpeff_info, params.vep_cache_preflight_check)
        snpeff_cache = CACHE_DOWNLOAD_ENSEMBLVEP_SNPEFF.out.snpeff_cache
        vep_cache = CACHE_DOWNLOAD_ENSEMBLVEP_SNPEFF.out.ensemblvep_cache
    }
    else {
        // Looks for cache information either locally or on the cloud
        UTILS_ANNOTATION_CACHE(
            params.vep_cache,
            vep_cache_version,
            params.vep_custom_args,
            vep_genome,
            vep_species,
            (params.vep_cache && ('vep' in tools || 'merge' in tools)),
            params.snpeff_cache,
            snpeff_db,
            (params.snpeff_cache && ('snpeff' in tools || 'merge' in tools)),
            "Please refer to https://nf-co.re/rnavar/docs/usage/#how-to-customise-snpeff-and-vep-annotation for more information.",
        )

        snpeff_cache = UTILS_ANNOTATION_CACHE.out.snpeff_cache
        vep_cache = UTILS_ANNOTATION_CACHE.out.ensemblvep_cache
    }

    vep_extra_files = []

    if (params.dbnsfp && params.dbnsfp_tbi) {
        vep_extra_files.add(file(params.dbnsfp, checkIfExists: true))
        vep_extra_files.add(file(params.dbnsfp_tbi, checkIfExists: true))
    }
    else if (params.dbnsfp && !params.dbnsfp_tbi) {
        System.err.println("DBNSFP: ${params.dbnsfp} has been provided with `--dbnsfp, but no dbnsfp_tbi has")
        System.err.println("cf: https://nf-co.re/rnavar/parameters/#dbnsfp")
        error("Execution halted due to dbnsfp inconsistency.")
    }

    if (params.spliceai_snv && params.spliceai_snv_tbi && params.spliceai_indel && params.spliceai_indel_tbi) {
        vep_extra_files.add(file(params.spliceai_indel, checkIfExists: true))
        vep_extra_files.add(file(params.spliceai_indel_tbi, checkIfExists: true))
        vep_extra_files.add(file(params.spliceai_snv, checkIfExists: true))
        vep_extra_files.add(file(params.spliceai_snv_tbi, checkIfExists: true))
    }

    // WORKFLOW: Run main workflow
    NFCORE_RNAVAR(
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.align,
        snpeff_cache,
        vep_cache,
        vep_extra_files,
        tools,
    )

    def collated_versions = softwareVersionsToYAML(
        softwareVersions: channel.topic("versions"),
        nextflowVersion: workflow.nextflow.version,
    ).collectFile(
        storeDir: "${params.outdir}/pipeline_info",
        name: 'nf_core_' + 'rnavar_software_' + 'mqc_' + 'versions.yml',
        sort: true,
        newLine: true,
    )

    def collated_reports = channel.topic("multiqc_files")
        .map { _meta, _process, _tool, reports -> reports }

    // MODULE: MultiQC
    // Present summary of reads, alignment, duplicates, BSQR stats for all samples as well as workflow summary/parameters as single report
    def multiqc_report = channel.empty()

    // MULTIQC
    def multiqc_files = channel.empty()

    multiqc_files = multiqc_files.mix(collated_versions)
    multiqc_files = multiqc_files.mix(collated_reports)

    def summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    def multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def methods_description = channel.value(methodsDescriptionText(multiqc_custom_methods_description))

    multiqc_files = multiqc_files.mix(workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    multiqc_files = multiqc_files.mix(methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC(
        multiqc_files.flatten().collect().map { files ->
            [
                [id: 'rnavar'],
                files,
                params.multiqc_config
                    ? file(params.multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }.filter { ('multiqc' in tools) }
    )
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()

    // SUBWORKFLOW: Run completion tasks
    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        multiqc_report,
    )

    publish:
    multiqc = MULTIQC.out.data.mix(MULTIQC.out.plots, MULTIQC.out.report)
    reports = channel.topic("multiqc_files").filter { _meta, _process, tool, _file ->
        return !(tool == 'gatk4' || (tool == 'snpeff' && !('snpeff' in tools)))
    }
}

output {
    multiqc {
        path "reports/multiqc"
    }
    reports {
        path { meta, _process, tool, file ->
            file >> "reports/${tool}/${meta.id}/"
        }
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_RNAVAR {
    take:
    samplesheet
    align
    snpeff_cache
    vep_cache
    vep_extra_files
    tools

    main:
    PREPARE_GENOME(
        params.bcftools_annotations,
        params.bcftools_annotations_tbi,
        resolveReference('dbsnp'),
        resolveReference('dbsnp_tbi'),
        resolveReference('dict'),
        resolveReference('exon_bed'),
        resolveReference('fasta'),
        resolveReference('fasta_fai'),
        resolveReference('gff'),
        resolveReference('gtf'),
        resolveReference('known_indels'),
        resolveReference('known_indels_tbi'),
        resolveReference('star_index', 'star'),
        params.feature_type,
        align,
        params.genome ?: "genome",
        tools,
    )

    // WORKFLOW: Run pipeline
    RNAVAR(
        samplesheet,
        PREPARE_GENOME.out.bcfann,
        PREPARE_GENOME.out.bcfann_tbi,
        params.bcftools_columns ? channel.fromPath(params.bcftools_columns).collect() : false,
        params.bcftools_header_lines ? channel.fromPath(params.bcftools_header_lines).collect() : channel.empty(),
        PREPARE_GENOME.out.dbsnp,
        PREPARE_GENOME.out.dbsnp_tbi,
        PREPARE_GENOME.out.dict,
        PREPARE_GENOME.out.exon_bed,
        PREPARE_GENOME.out.fasta,
        PREPARE_GENOME.out.fasta_fai,
        PREPARE_GENOME.out.gtf,
        PREPARE_GENOME.out.known_sites,
        PREPARE_GENOME.out.known_sites_tbi,
        PREPARE_GENOME.out.star_index,
        snpeff_cache,
        resolveReference('snpeff_db'),
        resolveReference('vep_genome'),
        resolveReference('vep_species'),
        resolveReference('vep_cache_version'),
        params.vep_include_fasta,
        vep_cache,
        vep_extra_files,
        params.aligner,
        params.star_ignore_sjdbgtf,
        tools,
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Get workflow summary for MultiQC
def paramsSummaryMultiqc(summary_params) {
    def summary_section = ''
    summary_params
        .keySet()
        .each { group ->
            def group_params = summary_params.get(group)
            // This gets the parameters of that particular group
            if (group_params) {
                summary_section += "    <p style=\"font-size:110%\"><b>${group}</b></p>\n"
                summary_section += "    <dl class=\"dl-horizontal\">\n"
                group_params
                    .keySet()
                    .sort()
                    .each { param ->
                        summary_section += "        <dt>${param}</dt><dd><samp>${group_params.get(param) ?: '<span style=\"color:#999999;\">N/A</a>'}</samp></dd>\n"
                    }
                summary_section += "    </dl>\n"
            }
        }

    def yaml_file_text = "id: '${workflow.manifest.name.replace('/', '-')}-summary'\n" as String
    yaml_file_text += "description: ' - this information is collected when the pipeline is started.'\n"
    yaml_file_text += "section_name: '${workflow.manifest.name} Workflow Summary'\n"
    yaml_file_text += "section_href: 'https://github.com/${workflow.manifest.name}'\n"
    yaml_file_text += "plot_type: 'html'\n"
    yaml_file_text += "data: |\n"
    yaml_file_text += "${summary_section}"

    return yaml_file_text
}

// Resolve a reference param: 'false' turns it off, unset (null) falls back to the --genome attribute
def resolveReference(String name, String attribute = name) {
    def value = params[name]
    return value == 'false' ? null : (value ?: getGenomeAttribute(attribute))
}
