// Nascent EU-RNA steps (GSE92250, HeLa EtU-labelled RNA in early, mid and late S phase; SOLiD
// colour-space reads). Tools come from the conda environment in env/nascent.yml (params.nascent_env);
// Python steps use params.python as in analysis.nf.

// Colour-space Bowtie index of hg19 + the human rDNA repeat (U13369). Built once (storeDir).
process NASCENT_INDEX {
    label 'index'
    storeDir "${params.cache_dir}/nascent_index"

    input:
    path genome
    path rdna

    output:
    path 'hg19_rDNA_cs'

    script:
    """
    mkdir hg19_rDNA_cs
    { cat ${genome}; sed '1s/.*/>rDNA_U13369/' ${rdna}; } > hg19_rDNA.fa
    ${params.nascent_env}/bin/bowtie-build -C hg19_rDNA.fa hg19_rDNA_cs/hg19_rDNA_cs > hg19_rDNA_cs/build.log 2>&1
    rm hg19_rDNA.fa
    """
}

// One run: trim params.nascent_trim colours from the 3' end, keep unique hits only (-m 1).
// The BAMs are kept in the cache (storeDir): the alignment takes up to 16 h per run.
// params.nascent_reads > 0 aligns only the first N reads (a quick test; use another --cache_dir).
process NASCENT_ALIGN {
    tag "${run}"
    label 'align'
    storeDir "${params.cache_dir}/nascent_bam"

    input:
    tuple val(run), path(fastq)
    path index

    output:
    tuple val(run), path("${run}.bam"), path("${run}.bam.bai"), path("${run}.idxstats"), path("${run}.bowtie.log")

    script:
    def reads = params.nascent_reads > 0 ? "| head -n ${4 * params.nascent_reads}" : ''
    """
    set -o pipefail
    B=${params.nascent_env}/bin
    \$B/bowtie -C -p ${task.cpus} -3 ${params.nascent_trim} -n 2 -l 25 -e 140 -m 1 --best --strata --chunkmbs 512 \\
        ${index}/hg19_rDNA_cs <(gunzip -c ${fastq} ${reads}) -S 2> ${run}.bowtie.log \\
        | \$B/samtools view -b -F 4 - | \$B/samtools sort -@ 4 -m 1G -o ${run}.bam -
    \$B/samtools index ${run}.bam
    \$B/samtools idxstats ${run}.bam > ${run}.idxstats
    """
}

// Gene-body counts over protein-coding genes, library strandedness from the T1 run, and the
// per-gene S-phase timing score.
process NASCENT_TIMING {
    label 'medium'
    cpus 8
    publishDir "${params.outdir}/nascent_rna", mode: 'copy'

    input:
    path sheet
    path bams          // <run>.bam, .bam.bai and .idxstats of every run
    path coding

    output:
    path 'nascent_timing.csv', emit: timing
    path 'counts/*'

    script:
    """
    B=${params.nascent_env}/bin
    mkdir counts
    ${params.python} ${projectDir}/../scripts/coding_saf.py ${coding} coding_genes.saf
    t1=\$(awk -F, '\$2=="T1"{print \$1}' ${sheet})
    for s in 1 2; do
        \$B/featureCounts -T ${task.cpus} -F SAF -a coding_genes.saf -s \$s -o counts/strand\$s.txt \$t1.bam > /dev/null 2>&1
    done
    a1=\$(awk '\$1=="Assigned"{print \$2}' counts/strand1.txt.summary)
    a2=\$(awk '\$1=="Assigned"{print \$2}' counts/strand2.txt.summary)
    st=0; [ \$((a1)) -gt \$((2*a2)) ] && st=1; [ \$((a2)) -gt \$((2*a1)) ] && st=2
    echo "assigned -s 1: \$a1, -s 2: \$a2 -> strand mode \$st" | tee counts/strand_mode.txt
    \$B/featureCounts -T ${task.cpus} -F SAF -a coding_genes.saf -s \$st -o counts/coding_genes.txt \\
        \$(awk -F, 'NR>1{print \$1".bam"}' ${sheet}) > counts/featurecounts.log 2>&1
    ${params.python} ${projectDir}/../scripts/nascent_timing.py counts/coding_genes.txt . ${sheet} nascent_timing.csv
    """
}

// HeLa RT and nascent timing at the histone loci, with the TPM+RT matched controls and the
// Mann-Whitney U test, plus the genome-wide gene table: the tables of analysis.ipynb sections 2 and 3.
process NASCENT_TABLES {
    label 'medium'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path coding
    path histones
    path rt_track
    path timing

    output:
    path 'nascent'

    script:
    """
    ${params.python} ${projectDir}/../scripts/nascent_rt_eu.py ${coding} ${histones} ${rt_track} ${timing} nascent \\
        --loci ${params.nascent_loci}
    """
}
