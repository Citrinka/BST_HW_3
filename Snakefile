configfile: "config/config.yaml"

SAMPLES = config["samples"]
READS_DIR = config["reads_dir"]

rule all:
	input:
		expand("results/01_qc_raw/{sample}_{read}_fastqc.{ext}", 
		sample=SAMPLES, read=[1, 2], ext=["html", "zip"]),
		expand("results/02_trimmed/{sample}.fastp.{ext}",
		sample=SAMPLES, ext=["html", "json"]),
		expand("results/02_trimmed/{sample}_{read}.trimmed.fastq.gz", 
		sample=SAMPLES, read=[1, 2]),
		expand("results/03_qc_trimmed/{sample}_{read}.trimmed_fastqc.{ext}", 
		sample=SAMPLES, read=[1, 2], ext=["html", "zip"]),
		expand("results/00_index/hisat2/genome.{i}.ht2",
		i=range(1,9)),
		expand("results/04_aligned/{sample}.sorted.bam", sample=SAMPLES),
		expand("results/04_aligned/{sample}.sorted.bam.bai", sample=SAMPLES),
		"results/05_counts/gene_counts.txt",
		"results/05_counts/gene_counts.txt.summary",
		"results/00_index/kallisto/transcript.idx",
		expand("results/06_kallisto/{sample}/abundance.tsv", sample=SAMPLES),
		expand("results/07_rseqc/bam_stat/{sample}.bam_stat.txt", sample=SAMPLES),
		"data/reference/gencode.v50.annotation.bed",
		expand("results/07_rseqc/infer_experiment/{sample}.infer_experiment.txt", sample=SAMPLES),
		expand("results/07_rseqc/read_distribution/{sample}.read_distribution.txt", sample=SAMPLES),
		expand("results/07_rseqc/gene_body_coverage/{sample}.geneBodyCoverage.txt", sample=SAMPLES),
		expand("results/07_rseqc/inner_distance/{sample}.inner_distance_freq.txt", sample=SAMPLES),
		"results/08_deeptools/bam_summary.npz",
		"results/08_deeptools/correlation_heatmap.png",
		"results/08_deeptools/correlation_matrix.tab",
		"results/08_deeptools/pca.png",
		"results/08_deeptools/pca_data.tab",
		"results/09_multiqc/multiqc_report.html"


rule fastQC_raw:
	input:
		r1=READS_DIR + "/{sample}_1.fastq.gz",
		r2=READS_DIR + "/{sample}_2.fastq.gz"
	output:
		html_1="results/01_qc_raw/{sample}_1_fastqc.html",
		zip_1="results/01_qc_raw/{sample}_1_fastqc.zip",	
		html_2="results/01_qc_raw/{sample}_2_fastqc.html",
		zip_2="results/01_qc_raw/{sample}_2_fastqc.zip"
	threads: 2
	conda: 
		"envs/fastqc.yaml"
	log:
		"logs/fastqc/{sample}.log"
	shell:
		"fastqc -t {threads} {input} -o results/01_qc_raw/ > {log} 2>&1"


rule trim:
	input:
		r1=READS_DIR + "/{sample}_1.fastq.gz",
		r2=READS_DIR + "/{sample}_2.fastq.gz"
	output:
		html="results/02_trimmed/{sample}.fastp.html",
		json="results/02_trimmed/{sample}.fastp.json",
		r1_fastp="results/02_trimmed/{sample}_1.trimmed.fastq.gz",
		r2_fastp="results/02_trimmed/{sample}_2.trimmed.fastq.gz"
	log:
		"logs/fastp/{sample}.log"
	threads: 2
	conda:
		"envs/fastp.yaml"
	shell: "fastp -w {threads} -i {input.r1} -I {input.r2} -o {output.r1_fastp} -O {output.r2_fastp} --html {output.html} --json {output.json} > {log} 2>&1"


rule fastQC_trimmed:
	input:
		r1="results/02_trimmed/{sample}_1.trimmed.fastq.gz",
		r2="results/02_trimmed/{sample}_2.trimmed.fastq.gz"
	output:
		html_1="results/03_qc_trimmed/{sample}_1.trimmed_fastqc.html",
		zip_1="results/03_qc_trimmed/{sample}_1.trimmed_fastqc.zip",
		html_2="results/03_qc_trimmed/{sample}_2.trimmed_fastqc.html",
		zip_2="results/03_qc_trimmed/{sample}_2.trimmed_fastqc.zip"
	log:
		"logs/fastqc/{sample}.trimmed.log"
	threads: 2
	conda:
		"envs/fastqc.yaml"
	shell:
		"fastqc -t {threads} {input} -o results/03_qc_trimmed/ > {log} 2>&1"


rule gunzip_genome:
	input:
		"data/reference/GRCh38.primary_assembly.genome.fa.gz"
	output:
		"data/reference/GRCh38.primary_assembly.genome.fa"
	shell:
		"gunzip -c {input} > {output}"


#Iš genomo padaromas indeksas
rule hisat2_index:
	input:
		genome="data/reference/GRCh38.primary_assembly.genome.fa"
	output:
		expand("results/00_index/hisat2/genome.{i}.ht2", i=range(1,9))
	params:
		prefix="results/00_index/hisat2/genome"
	log:
		"logs/hisat2/index.log"
	threads: 4
	conda:
		"envs/hisat2_samtools.yaml"
	shell:
		"hisat2-build -p {threads} {input.genome} {params.prefix} > {log} 2>&1"
	

#Lygina skaitymus su genomu
rule hisat2_align:
	input:
		r1="results/02_trimmed/{sample}_1.trimmed.fastq.gz",
		r2="results/02_trimmed/{sample}_2.trimmed.fastq.gz",
		index=expand("results/00_index/hisat2/genome.{i}.ht2", i=range(1,9))
	output:
		bam="results/04_aligned/{sample}.sorted.bam",
		bai="results/04_aligned/{sample}.sorted.bam.bai"
	params:
		prefix="results/00_index/hisat2/genome"
	log:
		"logs/hisat2/{sample}.align.log"
	threads: 4
	conda:
		"envs/hisat2_samtools.yaml"
	shell:
		"hisat2 -p {threads} -x {params.prefix} -1 {input.r1} -2 {input.r2} 2> {log} "
		"| samtools sort -@ 2 -o {output.bam} - "
		"&& samtools index {output.bam}"


rule featurecounts:
	input:
		bams=expand("results/04_aligned/{sample}.sorted.bam", sample=SAMPLES),
		annotations="data/reference/gencode.v50.annotation.gtf.gz"
	output:
		counts="results/05_counts/gene_counts.txt",
		summary="results/05_counts/gene_counts.txt.summary"
	log:
		"logs/featurecounts/featurecounts.log"
	threads: 4
	conda:
		"envs/subread.yaml"
	shell:
		"featureCounts -p --countReadPairs -s 0 -T {threads} -a {input.annotations} -o {output.counts} {input.bams} > {log} 2>&1"



rule kallisto_index:
	input:
		transcript="data/reference/gencode.v50.transcripts.fa.gz"
	output:
		index="results/00_index/kallisto/transcript.idx"
	log:
		"logs/kallisto/index.log"
	threads: 4
	conda:
		"envs/kallisto.yaml"
	shell:
		"kallisto index -t {threads} -i {output.index} {input.transcript} > {log} 2>&1"

	
rule kallisto_quant:
	input:
		index="results/00_index/kallisto/transcript.idx",
		r1_fastp="results/02_trimmed/{sample}_1.trimmed.fastq.gz",
		r2_fastp="results/02_trimmed/{sample}_2.trimmed.fastq.gz"
	output:
		abundance="results/06_kallisto/{sample}/abundance.tsv"
	params:
		outdir="results/06_kallisto/{sample}"
	log:
		"logs/kallisto/{sample}.quant.log"
	threads: 2
	conda:
		"envs/kallisto.yaml"
	shell:
		"kallisto quant -t {threads} -i {input.index} -o {params.outdir} {input.r1_fastp} {input.r2_fastp} > {log} 2>&1"


rule rseqc_bam_stat:
	input:
		bams="results/04_aligned/{sample}.sorted.bam"
	output:
		bam_stat="results/07_rseqc/bam_stat/{sample}.bam_stat.txt"
	log:
		"logs/rseqc/{sample}.bam_stat.log"
	conda:
		"envs/rseqc.yaml"
	shell:
		"bam_stat.py -i {input.bams} > {output.bam_stat} 2> {log}"


rule gtf_to_bed:
	input:
		gtf="data/reference/gencode.v50.annotation.gtf.gz"
	output:
		bed="data/reference/gencode.v50.annotation.bed"
	log:
		"logs/ucsc/gtf_to_bed.log"
	conda:
		"envs/ucsc.yaml"
	shell:
		"gunzip -c {input.gtf} > {output.bed}.tmp.gtf && "
		"gtfToGenePred -genePredExt {output.bed}.tmp.gtf {output.bed}.tmp.genePred > {log} 2>&1 && "
		"genePredToBed {output.bed}.tmp.genePred {output.bed} >> {log} 2>&1 && "
		"rm {output.bed}.tmp.gtf {output.bed}.tmp.genePred"


rule rseqc_infer_experiment:
	input:
		bam="results/04_aligned/{sample}.sorted.bam",
		bed="data/reference/gencode.v50.annotation.bed"
	output:
		"results/07_rseqc/infer_experiment/{sample}.infer_experiment.txt"
	log:
		"logs/rseqc/{sample}.infer_experiment.log"
	conda:
		"envs/rseqc.yaml"
	shell:
		"infer_experiment.py -r {input.bed} -i {input.bam} > {output} 2> {log}"


rule rseqc_read_distribution:
	input:
		bam="results/04_aligned/{sample}.sorted.bam",
		bed="data/reference/gencode.v50.annotation.bed"
	output:
		"results/07_rseqc/read_distribution/{sample}.read_distribution.txt"
	log:
		"logs/rseqc/{sample}.read_distribution.log"
	conda:
		"envs/rseqc.yaml"
	shell:
		"read_distribution.py -r {input.bed} -i {input.bam} > {output} 2> {log}"


rule bed_subsample:
	input:
		bed="data/reference/gencode.v50.annotation.bed"
	output:
		bed="data/reference/gencode.v50.annotation.every30th.bed"
	shell:
		"sed -n '0~30p' {input.bed} > {output.bed}"


rule rseqc_gene_body_coverage:
	input:
		bam="results/04_aligned/{sample}.sorted.bam",
		bai="results/04_aligned/{sample}.sorted.bam.bai",
		bed="data/reference/gencode.v50.annotation.every30th.bed"
	output:
		txt="results/07_rseqc/gene_body_coverage/{sample}.geneBodyCoverage.txt"
	params:
		prefix="results/07_rseqc/gene_body_coverage/{sample}"
	log:
		"logs/rseqc/{sample}.gene_body_coverage.log"
	conda:
		"envs/rseqc.yaml"
	shell:
		"geneBody_coverage.py -r {input.bed} -i {input.bam} -o {params.prefix} > {log} 2>&1"


rule rseqc_inner_distance:
	input:
		bam="results/04_aligned/{sample}.sorted.bam",
		bed="data/reference/gencode.v50.annotation.bed"
	output:
		freq="results/07_rseqc/inner_distance/{sample}.inner_distance_freq.txt"
	params:
		prefix="results/07_rseqc/inner_distance/{sample}"
	log:
		"logs/rseqc/{sample}.inner_distance.log"
	conda:
		"envs/rseqc.yaml"
	shell:
		"inner_distance.py -r {input.bed} -i {input.bam} -o {params.prefix} > {log} 2>&1"


rule deeptools_multibamsummary:
	input:
		bams=expand("results/04_aligned/{sample}.sorted.bam", sample=SAMPLES),
		bais=expand("results/04_aligned/{sample}.sorted.bam.bai", sample=SAMPLES)
	output:
		npz="results/08_deeptools/bam_summary.npz"
	log:
		"logs/deeptools/multibamsummary.log"
	threads: 4
	conda:
		"envs/deeptools.yaml"
	shell:
		"multiBamSummary bins --bamfiles {input.bams} --smartLabels -p {threads} "
		"-o {output.npz} > {log} 2>&1"


rule deeptools_plot_correlation:
	input:
		npz="results/08_deeptools/bam_summary.npz"
	output:
		plot="results/08_deeptools/correlation_heatmap.png",
		matrix="results/08_deeptools/correlation_matrix.tab"
	log:
		"logs/deeptools/plotcorrelation.log"
	conda:
		"envs/deeptools.yaml"
	shell:
		"plotCorrelation -in {input.npz} --corMethod spearman --whatToPlot heatmap "
		"--skipZeros --plotNumbers -o {output.plot} --outFileCorMatrix {output.matrix} > {log} 2>&1"


rule deeptools_plot_pca:
	input:
		npz="results/08_deeptools/bam_summary.npz"
	output:
		plot="results/08_deeptools/pca.png",
		data="results/08_deeptools/pca_data.tab"
	log:
		"logs/deeptools/plotpca.log"
	conda:
		"envs/deeptools.yaml"
	shell:
		"plotPCA -in {input.npz} --transpose -o {output.plot} --outFileNameData {output.data} > {log} 2>&1"

rule multiqc:
	input:
		expand("results/01_qc_raw/{sample}_{read}_fastqc.zip", sample=SAMPLES, read=[1, 2]),
		expand("results/02_trimmed/{sample}.fastp.json", sample=SAMPLES),
		expand("results/03_qc_trimmed/{sample}_{read}.trimmed_fastqc.zip", sample=SAMPLES, read=[1, 2]),
		expand("logs/hisat2/{sample}.align.log", sample=SAMPLES),
		"results/05_counts/gene_counts.txt.summary",
		expand("logs/kallisto/{sample}.quant.log", sample=SAMPLES),
		expand("results/07_rseqc/bam_stat/{sample}.bam_stat.txt", sample=SAMPLES),
		expand("results/07_rseqc/infer_experiment/{sample}.infer_experiment.txt", sample=SAMPLES),
		expand("results/07_rseqc/read_distribution/{sample}.read_distribution.txt", sample=SAMPLES),
		expand("results/07_rseqc/inner_distance/{sample}.inner_distance_freq.txt", sample=SAMPLES),
		expand("results/07_rseqc/gene_body_coverage/{sample}.geneBodyCoverage.txt", sample=SAMPLES),
		"results/08_deeptools/correlation_matrix.tab",
		"results/08_deeptools/pca_data.tab"
	output:
		html="results/09_multiqc/multiqc_report.html"
	params:
		outdir="results/09_multiqc",
		dirs="results/01_qc_raw results/02_trimmed results/03_qc_trimmed results/05_counts results/06_kallisto results/07_rseqc results/08_deeptools logs/hisat2 logs/kallisto"
	log:
		"logs/multiqc/multiqc.log"
	conda:
		"envs/multiqc.yaml"
	shell:
		"multiqc {params.dirs} -o {params.outdir} -n multiqc_report.html -f > {log} 2>&1"