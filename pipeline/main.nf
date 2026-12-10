#!/usr/bin/env nextflow
// Replication timing of replication-dependent histone genes across ENCODE cell lines (hg19).
//
// ENCODE wavelet-smoothed RT bigWigs (108 tracks, 50 cell-line labels)
// Every RT track -> per-gene RT score (TSS +/- 5 kb)
// ENCODE RNA-seq gene quantifications (104 files, 24 labels)
//   -> top 5% expressed protein-coding genes per label, RD histone genes excluded
// HeLa nascent EU-RNA (GSE92250, early/mid/late S phase; 4 SOLiD runs)
//   -> color-space alignment -> gene counts -> per-gene S-phase timing score
//   -> HeLa RT + nascent timing at the histone loci, TPM+RT matched controls
// All -> notebook inputs -> analysis.ipynb (sections 1-3) -> figures.
nextflow.enable.dsl = 2

include { FETCH as FETCH_REF; FETCH as FETCH_BW; FETCH as FETCH_RNA; FETCH as FETCH_UW; FETCH as FETCH_NASCENT } from './modules/fetch'
include { GENESETS; GENE_RT; RNASEQ_TOP5; ASSEMBLE; NOTEBOOK; REPROCESS_UW; QC_TRACKS } from './modules/analysis'
include { NASCENT_INDEX; NASCENT_ALIGN; NASCENT_TIMING; NASCENT_TABLES } from './modules/nascent'

def subset(rows, key, wanted) {
    wanted == 'all' ? rows : rows.findAll { it[key] in wanted.tokenize(',') }
}

workflow {
    def gtf_name = params.gencode_url.tokenize('/').last()
    FETCH_REF(Channel.of([gtf_name.tokenize('.')[1], 'ref', params.gencode_url, params.gencode_md5, gtf_name]))
    GENESETS(FETCH_REF.out, file(params.rd_histones))

    def hg19_sheet = file(params.samples_hg19)
    def bw_rows = subset(hg19_sheet.splitCsv(header: true), 'cell_line', params.cell_lines)
    FETCH_BW(Channel.fromList(bw_rows).map { r ->
        [r.file_accession, 'bigwig_hg19', r.url, r.md5sum, "${r.file_accession}.bigWig"] })
    def rna_sheet = file(params.samples_rnaseq)
    def rna_rows = subset(rna_sheet.splitCsv(header: true), 'cell_line', params.cell_lines)
    FETCH_RNA(Channel.fromList(rna_rows).map { r ->
        [r.file_accession, 'rnaseq', r.url, r.md5sum, "${r.file_accession}.tsv"] })
    RNASEQ_TOP5(rna_sheet, FETCH_RNA.out.map { it[1] }.collect(), GENESETS.out.coding, GENESETS.out.histones)

    // One per-gene RT score for every ENCODE track
    GENE_RT(FETCH_BW.out, GENESETS.out.coding.first())   // value channel: reused for every track
    def encode_rt = GENE_RT.out.map { it[1] }.collect()

    // Nascent EU-RNA timing (HeLa) and the section 2 and 3 tables
    def nascent = Channel.value([])
    if (params.nascent) {
        def nasc_sheet = file(params.samples_nascent)
        def rt_row = hg19_sheet.splitCsv(header: true).find { it.file_accession == params.nascent_rt_track }
        def refs = [
            ['genome', 'ref', params.hg19_fasta_url, params.hg19_fasta_md5, 'hg19_genome.fa'],
            ['rdna', 'ref', params.rdna_url, params.rdna_md5, 'rDNA_U13369.fa'],
            ['rt', 'bigwig_hg19', rt_row.url, rt_row.md5sum, "${rt_row.file_accession}.bigWig"]]
        def runs = nasc_sheet.splitCsv(header: true).collect { r ->
            [r.run, 'nascent_fastq', r.url, r.md5sum, "${r.run}.fastq.gz"] }
        def fetched = FETCH_NASCENT(Channel.fromList(refs + runs))
            .branch { genome: it[0] == 'genome'; rdna: it[0] == 'rdna'; rt: it[0] == 'rt'; fastq: true }
        NASCENT_INDEX(fetched.genome.map { it[1] }, fetched.rdna.map { it[1] })
        NASCENT_ALIGN(fetched.fastq, NASCENT_INDEX.out.first())
        NASCENT_TIMING(nasc_sheet, NASCENT_ALIGN.out.map { it[1..3] }.flatten().collect(), GENESETS.out.coding)
        nascent = NASCENT_TABLES(GENESETS.out.coding, GENESETS.out.histones, fetched.rt.map { it[1] },
                                 NASCENT_TIMING.out.timing)
    }

    ASSEMBLE(hg19_sheet, GENESETS.out.histones, RNASEQ_TOP5.out, encode_rt, nascent)
    NOTEBOOK(ASSEMBLE.out.inputs)   // analysis.ipynb, sections 1-3

    // QC (not used by the notebook): rebuild each UW Repli-seq track from its six fraction signals
    // (UCSC ENCODE archive) and compare it with the released ENCODE track.
    if (params.qc) {
        def order = ['G1b', 'S1', 'S2', 'S3', 'S4', 'G2']
        def uw_rows = file(params.samples_uw_fractions).splitCsv(header: true)
                          .findAll { params.cell_lines == 'all' || it.cell_line in params.cell_lines.tokenize(',') }
        def uw_label = uw_rows.collectEntries { [it.wavelet_accession, it.cell_line] }
        FETCH_UW(Channel.fromList(uw_rows).map { r ->
            ["${r.wavelet_accession}__${order.indexOf(r.fraction)}", 'uw_fractions', r.url, r.md5sum, r.file_name] })
        def grouped = FETCH_UW.out
            .map { id, f -> def (acc, i) = id.tokenize('__'); [acc, i as int, f] }
            .groupTuple(size: 6)
            .map { acc, idx, files -> [acc, uw_label[acc], [idx, files].transpose().sort { it[0] }.collect { it[1] }] }
        REPROCESS_UW(grouped)
        def pairs = REPROCESS_UW.out.join(FETCH_BW.out)        // [acc, label, rebuilt, encode]
            .toList()
        def label_of = { acc, label, n -> n > 1 ? "${label} (${acc})" : label }
        def pairs_csv = pairs.map { rows ->
            def counts = rows.countBy { it[1] }
            def f = file("${workflow.workDir}/uw_pairs.csv")
            f.text = 'label,encode,reprocessed\n' + rows.collect { r ->
                "\"${label_of(r[0], r[1], counts[r[1]])}\",${r[3].name},${r[2].name}" }.join('\n') + '\n'
            f }
        QC_TRACKS(pairs_csv, pairs.map { rows -> rows.collectMany { [it[2], it[3]] } })
    }
}
