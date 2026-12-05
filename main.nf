#!/usr/bin/env nextflow
/*
 * ampliconflow — 16S / ITS amplicon metagenomics for Illumina & long reads
 * =====================================================================
 * All branches converge on one platform-agnostic ASV table:
 *
 *  Illumina PE:  lane-merge → fastp → cutadapt(linked primers) → DADA2
 *                    (filterAndTrim → learnErrors → dada → mergePairs → removeBimeraDenovo)
 *  PacBio HiFi:  lane-merge → cutadapt(^F...rcR$, --revcomp) → EE-rate/length filter
 *                    → DADA2 (PacBioErrfun)            [--pacbio_denoiser dada2]
 *  ONT:          lane-merge → cutadapt(F...rcR, --revcomp) → EE-rate/length filter
 *                    → vsearch consensus OTUs           [--ont_denoiser cluster]
 *                      or vsearch --cluster_unoise      [--ont_denoiser unoise]
 *
 *  metadata + samplesheet → PREPARE_METADATA (one validated sample table)
 *  merge + content-hash ASV ids → [ref chimera] → taxonomy → decontam
 *        → final tables → phylogeny → diversity → ANCOM-BC2 → HTML report
 *
 * Branch policy: a platform branch runs only when the samplesheet contains
 * samples for it (empty channels simply produce no task). Analysis modules
 * that can be switched off (decontam, diversity, ANCOM-BC2, ref-chimera)
 * still run and emit valid placeholder outputs, so the report always builds.
 */

nextflow.enable.dsl = 2

include { PREPARE_METADATA     } from './modules/local/prepare_metadata/main'
include { CAT_FASTQ_PE         } from './modules/local/cat_fastq_pe/main'
include { CAT_FASTQ_SE         } from './modules/local/cat_fastq_se/main'
include { FASTP_PE             } from './modules/local/fastp_pe/main'
include { CUTADAPT_PRIMER_PE   } from './modules/local/cutadapt_primer_pe/main'
include { CUTADAPT_PRIMER_SE   } from './modules/local/cutadapt_primer_se/main'
include { VSEARCH_FASTQ_FILTER } from './modules/local/vsearch_fastq_filter/main'
include { DADA2_ILLUMINA       } from './modules/local/dada2_illumina/main'
include { DADA2_PACBIO         } from './modules/local/dada2_pacbio/main'
include { VSEARCH_DENOISE      } from './modules/local/vsearch_denoise/main'
include { MERGE_ASV_TABLES     } from './modules/local/merge_asv_tables/main'
include { VSEARCH_UCHIME_REF   } from './modules/local/vsearch_uchime_ref/main'
include { FILTER_CHIMERA_REF   } from './modules/local/filter_chimera_ref/main'
include { TAXONOMY_DADA2       } from './modules/local/taxonomy_dada2/main'
include { TAXONOMY_SINTAX      } from './modules/local/taxonomy_sintax/main'
include { TAXONOMY_BLAST_LCA   } from './modules/local/taxonomy_blast_lca/main'
include { DECONTAM             } from './modules/local/decontam/main'
include { FINALIZE_TABLE       } from './modules/local/finalize_table/main'
include { MAFFT                } from './modules/local/mafft/main'
include { FASTTREE             } from './modules/local/fasttree/main'
include { IQTREE               } from './modules/local/iqtree/main'
include { DIVERSITY            } from './modules/local/diversity/main'
include { ANCOMBC2             } from './modules/local/ancombc2/main'
include { MULTIQC_FASTQ        } from './modules/local/multiqc_fastq/main'
include { FASTQC               } from './modules/local/fastqc/main'
include { KRONA                } from './modules/local/krona/main'
include { KRAKEN2_BRACKEN      } from './modules/local/kraken2_bracken/main'
include { AMPFLOW_REPORT       } from './modules/local/ampflow_report/main'
include { COLLECT_VERSIONS     } from './modules/local/collect_versions/main'

// ---------------------------------------------------------------------------
// Primer presets (assets/primer_presets.tsv)
// The header row may be plain or commented ("# primer_set<TAB>marker...").
// ---------------------------------------------------------------------------
def loadPrimerPresets(String path) {
    def presets = [:]
    def f = new File(path)
    if (!f.exists()) return presets
    List header = null
    f.readLines().each { String line ->
        if (!line.trim()) return
        if (line.startsWith('#')) {
            def stripped = line.replaceFirst(/^#\s*/, '')
            if (header == null && stripped.startsWith('primer_set\t')) {
                header = stripped.split('\t', -1)*.trim()
            }
            return
        }
        def fields = line.split('\t', -1)*.trim()
        if (header == null) { header = fields; return }
        def m = [:]
        header.eachWithIndex { h, i -> m[h] = (i < fields.size()) ? fields[i] : '' }
        if (m.primer_set) presets[m.primer_set] = m
    }
    return presets
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------
def sanitizeId(String s) {
    if (!s || !s.trim()) error('Empty sample id in samplesheet')
    def clean = s.trim().replaceAll(/[^A-Za-z0-9._-]/, '_')
    if (clean.startsWith('.')) clean = "x${clean}"
    return clean
}

// Optional path parameters: null, '', or a bare flag (Nextflow turns `--x ''` into true) mean "unset"
def optPath(Object v) {
    if (v == null || v instanceof Boolean) return null
    def s = v.toString().trim()
    return s ? s : null
}

// Map free-text control labels onto negative | positive | '' (sample)
def normalizeControl(Object v, String sample) {
    def s = (v ?: '').toString().trim().toLowerCase()
    if (!s || s in ['na', 'none', 'sample', 'no', 'false', '0']) return ''
    if (s =~ /neg|blank|ntc|no.?template|extraction|kit|water|empty/) return 'negative'
    if (s =~ /pos|mock|std|standard|zymo|community/) return 'positive'
    error("Unrecognised control_type '${v}' for sample '${sample}' — use negative, positive, or leave empty")
}

def resolvePrimers(Map row, Map presets) {
    def setName  = (row.primer_set ?: params.primer_set ?: '').toString().trim()
    def explicit = params.primer_f || params.primer_r || row.primer_f || row.primer_r
    def preset   = setName ? presets[setName] : null
    // explicit primers override the preset entirely (including its amplicon length window),
    // unless the samplesheet row names its primer_set itself
    if (explicit && !row.primer_set) { preset = null; setName = 'custom' }
    if (setName && preset == null && !explicit) {
        error("Unknown primer_set '${setName}' (sample '${row.sample}'). " +
              "Available presets: ${presets.keySet().sort().join(', ')}. " +
              "Or give primer_f/primer_r explicitly.")
    }
    def f = (params.primer_f ?: row.primer_f ?: preset?.forward ?: '').toString().trim().toUpperCase()
    def r = (params.primer_r ?: row.primer_r ?: preset?.reverse ?: '').toString().trim().toUpperCase()
    if (f.size() > 0 != r.size() > 0) {
        error("Sample '${row.sample}': both a forward and a reverse primer are required (got F='${f}', R='${r}')")
    }
    [f, r].each { p ->
        if (p && !(p ==~ /^[ACGTURYSWKMBDHVN]+$/)) error("Sample '${row.sample}': primer '${p}' contains non-IUPAC characters")
    }
    return [f, r, preset, setName]
}

def checkChoice(String name, List allowed) {
    def v = params[name]?.toString()
    if (!(v in allowed)) error("Invalid --${name} '${v}' (allowed: ${allowed.join('|')})")
}

def checkChoiceList(String name, List allowed) {
    def vals = params[name].toString().split(',')*.trim().findAll { v -> v }
    def bad = vals.findAll { v -> !(v in allowed) }
    if (bad) error("Invalid value(s) in --${name}: ${bad.join(', ')} (allowed: ${allowed.join(', ')})")
}

def validateParams() {
    if (!params.input) error('No samplesheet supplied: use --input <samplesheet.csv>')
    checkChoice('tax_method',       ['dada2', 'sintax', 'blast_lca'])
    checkChoice('pacbio_denoiser',  ['dada2', 'unoise', 'cluster'])
    checkChoice('ont_denoiser',     ['cluster', 'unoise'])
    checkChoice('tree_tool',        ['fasttree', 'iqtree'])
    checkChoice('decontam_method',  ['frequency', 'prevalence', 'both'])
    checkChoice('bracken_level',    ['D', 'P', 'C', 'O', 'F', 'G', 'S'])
    if (params.run_kraken2 && !params.kraken2_db) error('--run_kraken2 true requires --kraken2_db <directory with the Kraken 2 and Bracken database files>')
    checkChoice('dada2_pooling',    ['true', 'false', 'pseudo'])
    checkChoiceList('alpha_metrics',    ['observed', 'shannon', 'simpson', 'invsimpson', 'chao1', 'ace'])
    checkChoiceList('beta_metrics',     ['bray', 'jaccard', 'aitchison'])
    checkChoiceList('unifrac_variants', ['unweighted', 'weighted'])

    if (params.run_diffabund) {
        if (!params.da_formula) error("--run_diffabund true requires --da_formula (e.g. '~ condition')")
        // the formula is passed to a shell command and parsed by R: keep it to plain model syntax
        if (!(params.da_formula.toString() ==~ /^\s*~?\s*[A-Za-z][A-Za-z0-9_.]*(\s*[+*:]\s*[A-Za-z][A-Za-z0-9_.]*)*\s*$/)) {
            error("--da_formula '${params.da_formula}' is not a supported formula. " +
                  "Use metadata column names joined by +, * or : (e.g. '~ batch + condition').")
        }
    }
    ['primer_mismatch', 'trunc_len_f', 'trunc_len_r', 'trunc_q', 'min_len', 'max_len',
     'lr_min_len', 'lr_max_len', 'vsearch_minsize', 'diversity_depth', 'rare_seed', 'blast_top_hits',
     'bracken_read_length', 'bracken_threshold'].each { n ->
        def v = params[n]
        if (!(v instanceof Number) && !(v.toString() ==~ /^\d+$/)) error("--${n} must be a non-negative integer (got '${v}')")
    }
    ['max_ee_f', 'max_ee_r', 'pacbio_maxee_rate', 'ont_maxee_rate', 'unoise_alpha', 'ont_cluster_id',
     'min_consensus', 'blast_perc_identity', 'decontam_threshold', 'decontam_prev_thresh',
     'da_prev_cut', 'da_lib_cut', 'dada2_omega_a', 'kraken2_confidence'].each { n ->
        def v = params[n]
        if (!(v instanceof Number) && !(v.toString() ==~ /^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/)) {
            error("--${n} must be a number (got '${v}')")
        }
    }
    if (params.lr_maxee != null && !(params.lr_maxee.toString() ==~ /^[0-9]*\.?[0-9]+$/)) {
        error("--lr_maxee must be a number (got '${params.lr_maxee}')")
    }
    if (params.vsearch_map_id != null && !(params.vsearch_map_id.toString() ==~ /^0?\.[0-9]+|1(\.0+)?$/)) {
        error("--vsearch_map_id must be in (0, 1] (got '${params.vsearch_map_id}')")
    }
}

// Relative FASTQ paths are resolved against the launch directory first, then
// against the samplesheet's own directory (so an uploaded folder containing the
// samplesheet and its reads works from anywhere).
def resolveFastq(String p, sf, String sample) {
    def s = p.trim()
    if (s.startsWith('/') || s.contains('://')) return file(s, checkIfExists: true)
    def fromCwd = file(s)
    if (fromCwd.exists()) return fromCwd
    def fromSheet = sf.parent.resolve(s)
    if (fromSheet.exists()) return fromSheet
    error("Sample '${sample}': FASTQ file not found: '${s}' (looked in ${fromCwd.parent} and ${sf.parent})")
}

// ---------------------------------------------------------------------------
// Samplesheet parsing + validation (eager → fails fast with a clear message)
// ---------------------------------------------------------------------------
def parseSamplesheet(String path, Map presets) {
    def sf = file(path, checkIfExists: true)
    def rows = []
    def idOrigin = [:]      // sanitized id -> raw id
    def idPlatform = [:]    // sanitized id -> platform
    def lineNo = 1
    sf.splitCsv(header: true, sep: ',', strip: true).each { row ->
        lineNo += 1
        def missing = ['sample', 'platform', 'fastq_1'].findAll { !row[it] || !row[it].toString().trim() }
        if (missing) {
            error("Samplesheet '${sf.name}' line ${lineNo}: missing value(s) for column(s): ${missing.join(', ')}")
        }
        def platform = row.platform.toString().trim().toLowerCase()
        def platformMap = [illumina: 'illumina', ont: 'ont', nanopore: 'ont',
                           pacbio: 'pacbio', pacbio_hifi: 'pacbio', hifi: 'pacbio']
        if (platform == 'iontorrent') {
            error("Sample '${row.sample}': Ion Torrent (single-end) data is not supported yet.")
        }
        if (!platformMap.containsKey(platform)) {
            error("Unsupported platform '${row.platform}' for sample '${row.sample}' — use illumina | ont | pacbio")
        }
        platform = platformMap[platform]

        def id = sanitizeId(row.sample.toString())
        if (idOrigin.containsKey(id) && idOrigin[id] != row.sample.toString().trim()) {
            error("Sample names '${idOrigin[id]}' and '${row.sample}' both become '${id}' after sanitizing; rename one.")
        }
        if (idPlatform.containsKey(id) && idPlatform[id] != platform) {
            error("Sample '${row.sample}' appears with two platforms (${idPlatform[id]}, ${platform}); sample names must be unique.")
        }
        idOrigin[id] = row.sample.toString().trim()
        idPlatform[id] = platform

        def (pf, pr, preset, setName) = resolvePrimers(row, presets)
        def ampMin = (preset?.amplicon_min ?: '').toString()
        def ampMax = (preset?.amplicon_max ?: '').toString()
        def meta = [
            id          : id,
            platform    : platform,
            marker      : (row.marker ?: params.marker).toString().trim().toUpperCase(),
            primer_set  : setName,
            primer_f    : pf,
            primer_r    : pr,
            amplicon_min: ampMin.isInteger() ? ampMin.toInteger() : 0,
            amplicon_max: ampMax.isInteger() ? ampMax.toInteger() : 0,
            control_type: normalizeControl(row.control_type, row.sample.toString())
        ]
        if (!(meta.marker ==~ /^[A-Z0-9_.-]+$/)) error("Invalid marker '${meta.marker}' for sample '${row.sample}'")

        def r1 = resolveFastq(row.fastq_1.toString(), sf, row.sample.toString())
        def r2 = row.fastq_2 ? resolveFastq(row.fastq_2.toString(), sf, row.sample.toString()) : null
        [r1, r2].findAll { it }.each { fq ->
            if (!(fq.name ==~ /.+\.(fastq|fq)(\.gz)?$/)) {
                error("Sample '${row.sample}': '${fq.name}' does not look like a FASTQ file (.fastq/.fq, optionally .gz)")
            }
        }
        if (platform == 'illumina' && !r2) {
            error("Illumina sample '${row.sample}' requires both fastq_1 and fastq_2")
        }
        if (platform != 'illumina' && r2) {
            error("Long-read sample '${row.sample}' must have an empty fastq_2 column")
        }
        rows << [meta, r1, r2]
    }
    if (!rows) error("Samplesheet '${sf.name}' contains no data rows")

    def markers = rows.collect { it[0].marker }.unique()
    if (markers.size() > 1) {
        error("Mixed markers in samplesheet (${markers.join(', ')}). Run the pipeline once per marker.")
    }
    def primerPairs = rows.collect { [it[0].primer_f, it[0].primer_r] }.unique()
    if (primerPairs.size() > 1) {
        error("Multiple primer combinations in samplesheet. Run the pipeline once per primer set.")
    }
    def allFiles = rows.collectMany { [it[1], it[2]].findAll { f -> f } }.collect { it.toString() }
    def dups = allFiles.groupBy { it }.findAll { _k, v -> v.size() > 1 }
    if (dups) error("The same FASTQ file is listed more than once: ${dups.keySet().join(', ')}")
    if (!rows.any { it[0].primer_f }) {
        log.warn "No primers configured — reads are assumed to be primer-free already."
    }
    return [rows, markers[0]]
}

// ---------------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------------
workflow {

    validateParams()
    def PRESETS = loadPrimerPresets("${projectDir}/assets/primer_presets.tsv")
    def (ROWS, MARKER) = parseSamplesheet(params.input.toString(), PRESETS)
    if (MARKER != params.marker.toString().toUpperCase()) {
        log.warn "Samplesheet marker '${MARKER}' overrides --marker '${params.marker}'; using '${MARKER}'."
    }

    // ---- long-read length window: explicit, else from the primer preset ----
    def firstMeta = ROWS[0][0]
    def primerLen = (firstMeta.primer_f ?: '').size() + (firstMeta.primer_r ?: '').size()
    def LR_MIN = params.lr_min_len as int
    def LR_MAX = params.lr_max_len as int
    if (LR_MIN == 0) LR_MIN = firstMeta.amplicon_min > 0 ? ((firstMeta.amplicon_min - primerLen) * 0.9).intValue() : 1000
    if (LR_MAX == 0) LR_MAX = firstMeta.amplicon_max > 0 ? Math.ceil((firstMeta.amplicon_max - primerLen) * 1.1).intValue() : 2000

    // ---- taxonomy reference ----------------------------------------------
    def TAXONOMY_REF = optPath((MARKER == 'ITS') ? params.ref_fasta_its
                             : (MARKER == '16S') ? params.ref_fasta_16s
                             : params.ref_fasta_custom)
    def TAXONOMY_ADDSPECIES = optPath((MARKER == 'ITS') ? params.ref_addspecies_its
                                    : (MARKER == '16S') ? params.ref_addspecies_16s
                                    : params.ref_addspecies_custom)
    if (!TAXONOMY_REF) {
        error("No reference database for marker '${MARKER}' — set --ref_fasta_16s / --ref_fasta_its / --ref_fasta_custom")
    }
    if (!file(TAXONOMY_REF).exists()) {
        error("Reference database not found: ${TAXONOMY_REF}\n" +
              "  Download one (see assets/get_databases.sh) and pass its path with --ref_fasta_${MARKER == 'ITS' ? 'its' : (MARKER == '16S' ? '16s' : 'custom')}")
    }
    def TAXONOMY_REF_FILE = file(TAXONOMY_REF)
    def ADDSPECIES_FILE = file("${projectDir}/assets/empty.fa")
    if (TAXONOMY_ADDSPECIES) {
        if (file(TAXONOMY_ADDSPECIES).exists()) {
            ADDSPECIES_FILE = file(TAXONOMY_ADDSPECIES)
        } else {
            log.warn "Species-assignment file not found (${TAXONOMY_ADDSPECIES}); species-level exact matching is skipped."
        }
    }

    log.info """\
    ─────────────────────────────────────────────────────────────
    ampliconflow v${workflow.manifest.version} | run ${workflow.runName}
    samplesheet     : ${params.input} (${ROWS.size()} rows)
    marker          : ${MARKER}  (primers: ${firstMeta.primer_f ?: '-'} / ${firstMeta.primer_r ?: '-'})
    tax method      : ${params.tax_method}
    reference       : ${TAXONOMY_REF}
    long reads      : PacBio → ${params.pacbio_denoiser}, ONT → ${params.ont_denoiser}, length ${LR_MIN}-${LR_MAX}
    decontam        : ${params.run_decontam ? params.decontam_method : 'off'}
    ref-chimera     : ${params.run_uchime_ref && optPath(params.uchime_ref) ? params.uchime_ref : 'off'}
    phylogeny       : ${params.build_phylogeny ? params.tree_tool : 'off'}
    diversity       : ${params.run_diversity ? 'on' : 'off'}
    diff. abundance : ${params.run_diffabund ? params.da_formula : 'off'}
    outdir          : ${params.outdir}
    ─────────────────────────────────────────────────────────────""".stripIndent()

    // helper-script staging (container-safe, hash-tracked)
    def BIN_PREPARE_META   = file("${projectDir}/bin/prepare_metadata.py")
    def BIN_DADA2_ILLUMINA = file("${projectDir}/bin/dada2_illumina.R")
    def BIN_DADA2_PACBIO   = file("${projectDir}/bin/dada2_pacbio.R")
    def BIN_MERGE          = file("${projectDir}/bin/merge_asv_tables.py")
    def BIN_FILTER_CHIMERA = file("${projectDir}/bin/filter_chimeras.py")
    def BIN_TAX_DADA2      = file("${projectDir}/bin/taxonomy_dada2.R")
    def BIN_TAX_PARSE      = file("${projectDir}/bin/parse_taxonomy_output.py")
    def BIN_DECONTAM       = file("${projectDir}/bin/decontam_contamination.R")
    def BIN_FINALIZE       = file("${projectDir}/bin/finalize_table.py")
    def BIN_DIVERSITY      = file("${projectDir}/bin/diversity_analysis.R")
    def BIN_ANCOMBC2       = file("${projectDir}/bin/ancombc2_analysis.R")
    def BIN_REPORT         = file("${projectDir}/bin/make_report.py")
    def BIN_VERSIONS       = file("${projectDir}/bin/collect_versions.py")
    def MQCONFIG           = file("${projectDir}/assets/multiqc_config.yml")
    def NO_FILE            = file("${projectDir}/assets/NO_FILE")

    // ---- sample metadata: user TSV + samplesheet facts, validated once ----
    def sampleInfo = ['sample\tplatform\tcontrol_type']
    ROWS.collect { it[0] }.unique { it.id }.each { m -> sampleInfo << "${m.id}\t${m.platform}\t${m.control_type}" }
    def USER_METADATA = optPath(params.metadata) ? file(optPath(params.metadata), checkIfExists: true) : NO_FILE
    PREPARE_METADATA(USER_METADATA, BIN_PREPARE_META,
                     sampleInfo.join('\n').bytes.encodeBase64().toString())
    def METADATA = PREPARE_METADATA.out.metadata

    // ---- lane merging (eager) --------------------------------------------
    def perSample = [:]
    ROWS.each { meta, r1, r2 ->
        if (!perSample.containsKey(meta.id)) perSample[meta.id] = [meta: meta, r1: [], r2: []]
        perSample[meta.id].r1 << r1
        if (r2) perSample[meta.id].r2 << r2
    }
    def illuminaEntries = []
    def longreadEntries = []
    perSample.each { _key, e ->
        e.r1 = e.r1.sort { a, b -> a.name <=> b.name }
        e.r2 = e.r2.sort { a, b -> a.name <=> b.name }
        e.meta.lanes = e.r1.size()
        (e.meta.platform == 'illumina' ? illuminaEntries : longreadEntries) << e
    }

    def ILLUMINA_CH = channel.fromList(illuminaEntries.collect { e -> [e.meta, e.r1, e.r2] })
    def LONGREAD_CH = channel.fromList(longreadEntries.collect { e -> [e.meta, e.r1] })

    // ---- Illumina branch --------------------------------------------------
    CAT_FASTQ_PE(ILLUMINA_CH)
    FASTP_PE(CAT_FASTQ_PE.out.reads, params.trim_adapters, params.polyg_trim)
    CUTADAPT_PRIMER_PE(FASTP_PE.out.reads, params.primer_mismatch, params.discard_untrimmed)

    def ILLUMINA_FLAT = CUTADAPT_PRIMER_PE.out.reads
        .map { _meta, r1, r2 -> [r1, r2] }
        .toSortedList { a, b -> a[0].name <=> b[0].name }
        .filter { pairs -> pairs.size() > 0 }          // no Illumina samples → no DADA2 task
        .map { pairs -> pairs.collectMany { it } }
    DADA2_ILLUMINA(ILLUMINA_FLAT, BIN_DADA2_ILLUMINA,
        params.trunc_len_f, params.trunc_len_r, params.max_ee_f, params.max_ee_r,
        params.trunc_q, params.min_len, params.max_len,
        params.dada2_pooling.toString(), params.dada2_omega_a)

    // ---- Long-read branch -------------------------------------------------
    CAT_FASTQ_SE(LONGREAD_CH)
    // raw-read QC for every platform (into MultiQC)
    if (params.run_fastqc) {
        FASTQC(CAT_FASTQ_PE.out.reads.map { meta, r1, r2 -> [meta, [r1, r2]] }
            .mix(CAT_FASTQ_SE.out.reads.map { meta, fq -> [meta, [fq]] }))
    }
    CUTADAPT_PRIMER_SE(CAT_FASTQ_SE.out.reads, params.primer_mismatch, params.discard_untrimmed)
    VSEARCH_FASTQ_FILTER(CUTADAPT_PRIMER_SE.out.reads, params.lr_maxee ?: 0,
                         params.pacbio_maxee_rate, params.ont_maxee_rate, LR_MIN, LR_MAX)

    def LR_ROUTED = VSEARCH_FASTQ_FILTER.out.reads
        .map { meta, fq -> [meta.platform == 'pacbio' ? params.pacbio_denoiser : params.ont_denoiser, meta, fq] }

    def PACBIO_DADA2_IN = LR_ROUTED
        .filter { mode, _meta, _fq -> mode == 'dada2' }
        .map { _mode, _meta, fq -> fq }
        .toSortedList { a, b -> a.name <=> b.name }
        .filter { it.size() > 0 }
    DADA2_PACBIO(PACBIO_DADA2_IN, BIN_DADA2_PACBIO, LR_MIN, LR_MAX, params.dada2_omega_a)

    // one vsearch task per (platform, mode); prefixes stay unique for the merge
    def VSEARCH_IN = LR_ROUTED
        .filter { mode, _meta, _fq -> mode != 'dada2' }
        .map { mode, meta, fq -> [["${meta.platform}_${mode}".toString(), mode], fq] }
        .groupTuple()
        .map { key, fqs -> [key[0], key[1], fqs.sort { it.name }] }
    VSEARCH_DENOISE(VSEARCH_IN, params.vsearch_minsize, params.unoise_alpha,
                    params.ont_cluster_id, params.vsearch_map_id ?: 0)

    // ---- converge: content-hash ASV identities ----------------------------
    def ASV_SEQS = DADA2_ILLUMINA.out.seqfiles
        .mix(DADA2_PACBIO.out.seqfiles, VSEARCH_DENOISE.out.seqfiles).collect()
    def ASV_COUNTS = DADA2_ILLUMINA.out.countfiles
        .mix(DADA2_PACBIO.out.countfiles, VSEARCH_DENOISE.out.countfiles).collect()
    MERGE_ASV_TABLES(ASV_SEQS, ASV_COUNTS, BIN_MERGE)

    // ---- reference-based chimera removal ----------------------------------
    def UCHIME_REF_FILE = (params.run_uchime_ref && optPath(params.uchime_ref))
        ? file(optPath(params.uchime_ref), checkIfExists: true)
        : file("${projectDir}/assets/empty.fa")
    VSEARCH_UCHIME_REF(MERGE_ASV_TABLES.out.seqs, UCHIME_REF_FILE)
    FILTER_CHIMERA_REF(MERGE_ASV_TABLES.out.seqs, MERGE_ASV_TABLES.out.counts,
                       VSEARCH_UCHIME_REF.out.nonchimeras, BIN_FILTER_CHIMERA, params.remove_chimeras)

    // ---- taxonomy ---------------------------------------------------------
    def TAXONOMY_CH
    def TAXONOMY_VERSIONS
    if (params.tax_method == 'sintax') {
        TAXONOMY_SINTAX(FILTER_CHIMERA_REF.out.seqs, TAXONOMY_REF_FILE, params.min_consensus, BIN_TAX_PARSE)
        TAXONOMY_CH = TAXONOMY_SINTAX.out.taxonomy
        TAXONOMY_VERSIONS = TAXONOMY_SINTAX.out.versions
    } else if (params.tax_method == 'blast_lca') {
        TAXONOMY_BLAST_LCA(FILTER_CHIMERA_REF.out.seqs, TAXONOMY_REF_FILE,
                           params.blast_perc_identity, params.blast_top_hits,
                           params.min_consensus, BIN_TAX_PARSE)
        TAXONOMY_CH = TAXONOMY_BLAST_LCA.out.taxonomy
        TAXONOMY_VERSIONS = TAXONOMY_BLAST_LCA.out.versions
    } else {
        TAXONOMY_DADA2(FILTER_CHIMERA_REF.out.seqs, TAXONOMY_REF_FILE, ADDSPECIES_FILE,
                       BIN_TAX_DADA2, params.tax_try_rc)
        TAXONOMY_CH = TAXONOMY_DADA2.out.taxonomy
        TAXONOMY_VERSIONS = TAXONOMY_DADA2.out.versions
    }

    // ---- contamination ----------------------------------------------------
    DECONTAM(FILTER_CHIMERA_REF.out.counts, TAXONOMY_CH, METADATA, BIN_DECONTAM,
             params.run_decontam, params.decontam_method,
             params.decontam_threshold, params.decontam_prev_thresh)

    // ---- final tables -----------------------------------------------------
    FINALIZE_TABLE(FILTER_CHIMERA_REF.out.seqs, FILTER_CHIMERA_REF.out.counts, TAXONOMY_CH,
                   DECONTAM.out.contaminants, METADATA, BIN_FINALIZE,
                   params.remove_contaminants, params.exclude_controls, params.remove_organelles)
    if (params.run_krona) KRONA(FINALIZE_TABLE.out.krona.collect())

    // ---- phylogeny & diversity --------------------------------------------
    def TREE_CH
    def TREE_VERSIONS = channel.empty()
    if (params.build_phylogeny) {
        MAFFT(FINALIZE_TABLE.out.seqs)
        if (params.tree_tool == 'iqtree') {
            IQTREE(MAFFT.out.alignment)
            TREE_CH = IQTREE.out.tree
            TREE_VERSIONS = MAFFT.out.versions.mix(IQTREE.out.versions)
        } else {
            FASTTREE(MAFFT.out.alignment)
            TREE_CH = FASTTREE.out.tree
            TREE_VERSIONS = MAFFT.out.versions.mix(FASTTREE.out.versions)
        }
    } else {
        TREE_CH = channel.value(file("${projectDir}/assets/empty.newick"))
    }

    DIVERSITY(FINALIZE_TABLE.out.counts, TREE_CH, METADATA, BIN_DIVERSITY,
              params.run_diversity, params.diversity_depth, params.rare_seed,
              params.alpha_metrics, params.beta_metrics, params.unifrac_variants)

    // ---- differential abundance -------------------------------------------
    ANCOMBC2(FINALIZE_TABLE.out.counts, TAXONOMY_CH, METADATA, BIN_ANCOMBC2,
             params.run_diffabund, params.da_formula ?: '',
             params.da_prev_cut, params.da_lib_cut)

    // ---- QC aggregation & report ------------------------------------------
    def MULTIQC_REPORT
    if (params.run_multiqc) {
        MULTIQC_FASTQ(params.run_fastqc ? FASTQC.out.zip.collect().ifEmpty([]) : channel.value([]),
                      FASTP_PE.out.json.collect().ifEmpty([]),
                      CUTADAPT_PRIMER_PE.out.logs.mix(CUTADAPT_PRIMER_SE.out.logs).collect().ifEmpty([]),
                      DADA2_ILLUMINA.out.tracking.mix(DADA2_PACBIO.out.tracking).collect().ifEmpty([]),
                      MQCONFIG)
        MULTIQC_REPORT = MULTIQC_FASTQ.out.report
    } else {
        MULTIQC_REPORT = channel.value(NO_FILE)
    }

    def paramMap = [:]
    params.each { k, v -> paramMap[k] = v?.toString() }
    AMPFLOW_REPORT(MERGE_ASV_TABLES.out.counts, FINALIZE_TABLE.out.counts, FINALIZE_TABLE.out.seqs,
                   TAXONOMY_CH, DECONTAM.out.stats, DIVERSITY.out.figures.collect().ifEmpty([]),
                   ANCOMBC2.out.results, MULTIQC_REPORT, METADATA,
                   FINALIZE_TABLE.out.log, BIN_REPORT,
                   groovy.json.JsonOutput.toJson(paramMap).bytes.encodeBase64().toString())

    // ---- version manifest --------------------------------------------------
    // ---- optional read-level profile with Kraken 2 + Bracken (for comparison with the ASV table)
    if (params.run_kraken2) {
        def KRAKEN_IN = FASTP_PE.out.reads.map { meta, r1, r2 -> [meta, [r1, r2]] }
            .mix(VSEARCH_FASTQ_FILTER.out.reads.map { meta, fq -> [meta, [fq]] })
        KRAKEN2_BRACKEN(KRAKEN_IN, file(params.kraken2_db, checkIfExists: true), params.bracken_read_length,
                        params.bracken_level, params.kraken2_confidence, params.bracken_threshold)
    }

    def VERSIONS = channel.empty().mix(
        PREPARE_METADATA.out.versions,
        CAT_FASTQ_PE.out.versions, CAT_FASTQ_SE.out.versions, FASTP_PE.out.versions,
        CUTADAPT_PRIMER_PE.out.versions, CUTADAPT_PRIMER_SE.out.versions,
        VSEARCH_FASTQ_FILTER.out.versions, DADA2_ILLUMINA.out.versions,
        DADA2_PACBIO.out.versions, VSEARCH_DENOISE.out.versions,
        MERGE_ASV_TABLES.out.versions, VSEARCH_UCHIME_REF.out.versions,
        FILTER_CHIMERA_REF.out.versions, TAXONOMY_VERSIONS,
        DECONTAM.out.versions, FINALIZE_TABLE.out.versions, TREE_VERSIONS,
        DIVERSITY.out.versions, ANCOMBC2.out.versions, AMPFLOW_REPORT.out.versions)
    if (params.run_multiqc) VERSIONS = VERSIONS.mix(MULTIQC_FASTQ.out.versions)
    if (params.run_fastqc)  VERSIONS = VERSIONS.mix(FASTQC.out.versions)
    if (params.run_krona)   VERSIONS = VERSIONS.mix(KRONA.out.versions)
    if (params.run_kraken2) VERSIONS = VERSIONS.mix(KRAKEN2_BRACKEN.out.versions)
    COLLECT_VERSIONS(VERSIONS.collect(), BIN_VERSIONS,
                     workflow.nextflow.version.toString(), workflow.manifest.version)

    // captured: inside the handler closure `workflow`/`params` do not resolve
    def wf = workflow
    def outdir = params.outdir
    wf.onComplete {
        log.info """\
        ─────────────────────────────────────────────────────────────
        ampliconflow ${wf.manifest.version} ${wf.success ? 'completed successfully' : 'FAILED'}
        duration        : ${wf.duration}
        completed at    : ${wf.complete}
        results         : ${outdir}
        report          : ${outdir}/ampflow_report/ampliconflow_report.html
        ─────────────────────────────────────────────────────────────""".stripIndent()
    }
}
