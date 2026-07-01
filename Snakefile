# Snakemake workflow for LUAD RNA-seq analysis
# Main steps: download -> qc -> trim -> align -> count -> deseq2 -> enrichment

import os
import yaml

configfile: "config.yaml"

SAMPLES = list(config["samples"].keys())
SRA_IDS = list(config["samples"].values())
TUMOR_SAMPLES = config["groups"]["tumor"]
NORMAL_SAMPLES = config["groups"]["normal"]
CONTRAST_NAME = config["contrast"]["name"]

wildcard_constraints:
    sample="|".join(SAMPLES)

# Default target - run everything

rule all:
    input:
        # QC reports
        expand("results/fastqc_raw/{sample}_fastqc.html", sample=SAMPLES),
        expand("results/fastqc_trimmed/{sample}_trimmed_fastqc.html", sample=SAMPLES),
        "results/multiqc/multiqc_report.html",
        # Trimmed reads
        expand("results/trimmed/{sample}_trimmed.fastq.gz", sample=SAMPLES),
        # Alignment (BAM files)
        expand("results/aligned/{sample}_Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        # Count matrix
        "results/counts/gene_counts.tsv",
        "results/counts/gene_counts.summary",
        # DESeq2 results
        "results/deseq2/DESeq2_results.tsv",
        "results/deseq2/DESeq2_significant_genes.tsv",
        "results/deseq2/normalized_counts.tsv",
        # Plots
        "results/deseq2/PCA_plot.pdf",
        "results/deseq2/volcano_plot.pdf",
        "results/deseq2/heatmap_top50.pdf",
        "results/deseq2/MA_plot.pdf",
        "results/deseq2/sample_distance_heatmap.pdf",
        # Enrichment
        "results/enrichment/GO_enrichment.tsv",
        "results/enrichment/KEGG_enrichment.tsv",
        "results/enrichment/GO_dotplot.pdf",
        "results/enrichment/KEGG_dotplot.pdf",
        "results/enrichment/GO_network.pdf",
        "results/enrichment/enrichment_report.html",

# 1. Download reference genome and annotation
rule download_reference:
    """Download GENCODE reference genome and annotation."""
    output:
        genome=config["reference"]["genome_fa"],
        annotation=config["reference"]["annotation_gtf"],
    conda:
        "environment.yml"
    shell:
        """
        echo "[$(date)] Downloading reference genome..."
        wget -q -O {output.genome}.gz {config[reference][genome_url]} 2>/dev/null || \
            curl -s -o {output.genome}.gz {config[reference][genome_url]}
        pigz -d -f {output.genome}.gz

        echo "[$(date)] Downloading annotation..."
        wget -q -O {output.annotation}.gz {config[reference][annotation_url]} 2>/dev/null || \
            curl -s -o {output.annotation}.gz {config[reference][annotation_url]}
        pigz -d -f {output.annotation}.gz

        echo "[$(date)] Reference downloaded."
        """

# 2. Build STAR index from reference
rule star_index:
    """Build STAR genome index for GRCh38."""
    input:
        genome=config["reference"]["genome_fa"],
        annotation=config["reference"]["annotation_gtf"],
    output:
        directory(config["reference"]["star_index"]),
    params:
        index_dir=config["reference"]["star_index"],
        threads=config["star"]["threads"],
    conda:
        "environment.yml"
    shell:
        """
        mkdir -p {params.index_dir}
        echo "[$(date)] Building STAR index..."
        STAR --runMode genomeGenerate \
            --genomeDir {params.index_dir} \
            --genomeFastaFiles {input.genome} \
            --sjdbGTFfile {input.annotation} \
            --sjdbOverhang 100 \
            --runThreadN {params.threads} \
            --genomeSAindexNbases 12
        echo "[$(date)] STAR index built."
        """

# 3. Download SRA and dump to FASTQ
rule download_sra:
    """Download SRA accessions and dump paired-end FASTQ."""
    output:
        r1="data/{sample}_1.fastq.gz",
        r2="data/{sample}_2.fastq.gz",
    params:
        sra=lambda wc: config["samples"][wc.sample],
        sample="{sample}",
    threads: 4
    conda:
        "environment.yml"
    shell:
        """
        sra_id={params.sra}
        echo "[$(date)] Downloading SRA: $sra_id (sample: {params.sample})"

        # Download SRA file
        prefetch $sra_id --max-size 50G -O data/

        # Convert to FASTQ (paired-end, split reads)
        fasterq-dump data/$sra_id/$sra_id.sra \
            --outdir data/ \
            --split-files \
            --threads {threads} \
            --temp data/tmp/

        # Rename to sample names
        mv data/$sra_id_1.fastq {output.r1%.gz}
        mv data/$sra_id_2.fastq {output.r2%.gz}

        # Compress
        pigz -f {output.r1%.gz}
        pigz -f {output.r2%.gz}

        # Clean up SRA file
        rm -rf data/$sra_id/

        echo "[$(date)] SRA download complete: $sra_id"
        """

# 4. Raw read QC (FastQC)
rule fastqc_raw:
    """Check raw read quality with FastQC."""
    input:
        r1="data/{sample}_1.fastq.gz",
        r2="data/{sample}_2.fastq.gz",
    output:
        html="results/fastqc_raw/{sample}_fastqc.html",
        zip="results/fastqc_raw/{sample}_fastqc.zip",
    threads: 2
    conda:
        "environment.yml"
    shell:
        """
        fastqc {input.r1} {input.r2} \
            --outdir results/fastqc_raw/ \
            --threads {threads} \
            --quiet
        """

# 5. Trim reads with fastp
rule fastp_trim:
    """Trim adapters and low-quality bases with fastp."""
    input:
        r1="data/{sample}_1.fastq.gz",
        r2="data/{sample}_2.fastq.gz",
    output:
        r1="results/trimmed/{sample}_trimmed.fastq.gz",
        r2="results/trimmed/{sample}_R2_trimmed.fastq.gz",
        html="results/trimmed/{sample}_fastp.html",
        json="results/trimmed/{sample}_fastp.json",
    params:
        qual=config["fastp"]["qualified_quality_phred"],
        unqual=config["fastp"]["unqualified_percent_limit"],
        min_len=config["fastp"]["min_length"],
        threads=config["fastp"]["threads"],
    threads: 4
    conda:
        "environment.yml"
    shell:
        """
        echo "[$(date)] Trimming sample: {wildcards.sample}"

        fastp \
            --in1 {input.r1} \
            --in2 {input.r2} \
            --out1 {output.r1} \
            --out2 {output.r2} \
            --qualified_quality_phred {params.qual} \
            --unqualified_percent_limit {params.unqual} \
            --length_required {params.min_len} \
            --detect_adapter_for_pe \
            --trim_poly_g \
            --trim_poly_x \
            --cut_front \
            --cut_tail \
            --thread {params.threads} \
            --html {output.html} \
            --json {output.json} \
            2> results/trimmed/{wildcards.sample}_fastp.log

        echo "[$(date)] Trimming complete: {wildcards.sample}"
        """

# 6. Post-trim QC
rule fastqc_trimmed:
    """Check trimmed read quality with FastQC."""
    input:
        r1="results/trimmed/{sample}_trimmed.fastq.gz",
        r2="results/trimmed/{sample}_R2_trimmed.fastq.gz",
    output:
        html="results/fastqc_trimmed/{sample}_trimmed_fastqc.html",
        zip="results/fastqc_trimmed/{sample}_trimmed_fastqc.zip",
    threads: 2
    conda:
        "environment.yml"
    shell:
        """
        fastqc {input.r1} {input.r2} \
            --outdir results/fastqc_trimmed/ \
            --threads {threads} \
            --quiet
        """

# 7. Align reads with STAR
rule star_align:
    """Align trimmed reads to GRCh38 with STAR."""
    input:
        r1="results/trimmed/{sample}_trimmed.fastq.gz",
        r2="results/trimmed/{sample}_R2_trimmed.fastq.gz",
        index=rules.star_index.output,
    output:
        bam="results/aligned/{sample}_Aligned.sortedByCoord.out.bam",
        log="results/aligned/{sample}_Log.final.out",
    params:
        index_dir=config["reference"]["star_index"],
        threads=config["star"]["threads"],
        multimap=config["star"]["outFilterMultimapNmax"],
        mismatch=config["star"]["outFilterMismatchNmax"],
        filter_type=config["star"]["outFilterType"],
        overhang_min=config["star"]["alignSJoverhangMin"],
        db_overhang=config["star"]["alignSJDBoverhangMin"],
    threads: 8
    conda:
        "environment.yml"
    shell:
        """
        echo "[$(date)] Aligning sample: {wildcards.sample}"

        STAR \
            --genomeDir {params.index_dir} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --outFileNamePrefix results/aligned/{wildcards.sample}_ \
            --outSAMtype BAM SortedByCoordinate \
            --outFilterMultimapNmax {params.multimap} \
            --outFilterMismatchNmax {params.mismatch} \
            --outFilterType {params.filter_type} \
            --alignSJoverhangMin {params.overhang_min} \
            --alignSJDBoverhangMin {params.db_overhang} \
            --runThreadN {params.threads} \
            --quantMode GeneCounts \
            --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample} PL:ILLUMINA \
            --outWigType None

        # Create index for the BAM
        samtools index {output.bam}

        echo "[$(date)] Alignment complete: {wildcards.sample}"
        """

# 8. MultiQC summary report
rule multiqc:
    """Collect all QC outputs into one MultiQC report."""
    input:
        fastqc_raw=expand("results/fastqc_raw/{sample}_fastqc.zip", sample=SAMPLES),
        fastqc_trimmed=expand("results/fastqc_trimmed/{sample}_trimmed_fastqc.zip", sample=SAMPLES),
        fastp=expand("results/trimmed/{sample}_fastp.json", sample=SAMPLES),
        star_logs=expand("results/aligned/{sample}_Log.final.out", sample=SAMPLES),
    output:
        "results/multiqc/multiqc_report.html",
    conda:
        "environment.yml"
    shell:
        """
        multiqc results/ \
            --outdir results/multiqc/ \
            --filename multiqc_report \
            --title "Cancer_RNAseq_MultiQC_Report" \
            --force
        """

# 9. Count reads per gene with featureCounts
rule featurecounts:
    """Count reads mapping to each gene with featureCounts."""
    input:
        bams=expand("results/aligned/{sample}_Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        annotation=config["reference"]["annotation_gtf"],
    output:
        counts="results/counts/gene_counts.tsv",
        summary="results/counts/gene_counts.summary",
    params:
        threads=config["featurecounts"]["threads"],
        strand=config["featurecounts"]["strand_specific"],
        feature=config["featurecounts"]["feature_type"],
        attr=config["featurecounts"]["attribute_type"],
        min_mapq=config["featurecounts"]["min_mapq"],
    threads: 4
    conda:
        "environment.yml"
    shell:
        """
        echo "[$(date)] Quantifying gene counts..."

        featureCounts \
            -T {params.threads} \
            -s {params.strand} \
            -t {params.feature} \
            -g {params.attr} \
            -Q {params.min_mapq} \
            -p --countReadPairs \
            -a {input.annotation} \
            -o {output.counts} \
            {input.bams}

        echo "[$(date)] Quantification complete."
        """

# 10. DESeq2 differential expression
rule deseq2_analysis:
    """Run DESeq2 to find DEGs and draw PCA/volcano/heatmap/MA plots."""
    input:
        counts="results/counts/gene_counts.tsv",
        script="scripts/deseq2_analysis.R",
    output:
        results="results/deseq2/DESeq2_results.tsv",
        sig_genes="results/deseq2/DESeq2_significant_genes.tsv",
        norm_counts="results/deseq2/normalized_counts.tsv",
        pca="results/deseq2/PCA_plot.pdf",
        volcano="results/deseq2/volcano_plot.pdf",
        heatmap="results/deseq2/heatmap_top50.pdf",
        ma="results/deseq2/MA_plot.pdf",
        dist_heatmap="results/deseq2/sample_distance_heatmap.pdf",
    params:
        tumor=TUMOR_SAMPLES,
        normal=NORMAL_SAMPLES,
        contrast_name=CONTRAST_NAME,
        pvalue=config["deseq2"]["pvalue_cutoff"],
        log2fc=config["deseq2"]["log2fc_cutoff"],
    conda:
        "environment.yml"
    script:
        "scripts/deseq2_analysis.R"

# 11. GO/KEGG enrichment with clusterProfiler
rule enrichment_analysis:
    """GO and KEGG enrichment analysis with clusterProfiler."""
    input:
        deseq2_results="results/deseq2/DESeq2_significant_genes.tsv",
        deseq2_all="results/deseq2/DESeq2_results.tsv",
        script="scripts/enrichment_analysis.R",
    output:
        go="results/enrichment/GO_enrichment.tsv",
        kegg="results/enrichment/KEGG_enrichment.tsv",
        go_plot="results/enrichment/GO_dotplot.pdf",
        kegg_plot="results/enrichment/KEGG_dotplot.pdf",
        go_network="results/enrichment/GO_network.pdf",
        report="results/enrichment/enrichment_report.html",
    params:
        pvalue=config["enrichment"]["pvalue_cutoff"],
        qvalue=config["enrichment"]["qvalue_cutoff"],
        org_db=config["enrichment"]["organism_db"],
    conda:
        "environment.yml"
    script:
        "scripts/enrichment_analysis.R"

# Clean up generated files
rule clean:
    """Delete all results, data, and reference files."""
    shell:
        """
        rm -rf results/ data/ reference/
        echo "Cleaned results, data, and reference directories."
        """

# Draw DAG (needs graphviz)
rule dag:
    """Generate workflow DAG as PDF."""
    output:
        "workflow_dag.pdf"
    shell:
        """
        snakemake --dag | dot -Tpdf > {output}
        echo "Workflow DAG saved to {output}"
        """
