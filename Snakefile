configfile: "config/config.yaml"
environments: "env/*.yaml"

SAMPLES = config["samples"]


rule all:
	input:
		expand("results/01_qc_raw/{sample}_{read}_fastqc.{ext}", 
		sample=SAMPLES, read=[1, 2], ext=["html", "zip"])

rule fastQC_raw:
	input:
		r1="data/raw/{sample}_1.fastq.gz",
		r2="data/raw/{sample}_2.fastq.gz"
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
		r1="data/raw/{sample}_1.fastq.gz",
		r2="data/raw/{sample}_2.fastq.gz"
	output:
		html="results/02_trimmed/{sample}.fastp.html",
		json="results/02_trimmed/{sample}.fastp.json",
		r1_fastp="results/02_trimmed/{sample}_1.fastp",
		r2_fastp="results/02_trimmed/{sample}_2.fastp"
	log:
		"logs/fastp/{sample}.log"
	threads:
	conda:
	shell:

