HW_3: Eukaryotic RNA-seq analysis with Snakemake
 
This Snakemake workflow analyses paired-end RNA-seq data (4 human samples,
GEO GSE52778): FastQC, fastp, HISAT2 + featureCounts, kallisto, RSeQC,
deepTools and MultiQC.
 
REQUIREMENTS
- conda/mamba with an environment that has Snakemake (tested with 9.27.1)
- SLURM (only needed for run_snakemake.sh)
The tool environments (envs/*.yaml) are created automatically by Snakemake.
 
INPUT DATA (not in the repository)
- Reads: data/raw/<sample>_1.fastq.gz and data/raw/<sample>_2.fastq.gz
- Reference files in data/reference/ (GENCODE v50, GRCh38):
    GRCh38.primary_assembly.genome.fa.gz
    gencode.v50.annotation.gtf.gz
    gencode.v50.transcripts.fa.gz
 
CONFIGURATION
config/config.yaml has the list of sample IDs (samples) and the folder with
the reads (reads_dir). To analyse other samples of the same type, change the
sample list. Reference file paths and the featureCounts strandedness (-s 0,
unstranded) are set in the Snakefile.
 
HOW TO RUN
1. Dry run:
     snakemake -n --software-deployment-method conda
2. Run on the SLURM cluster:
     sbatch run_snakemake.sh
   or directly:
     snakemake --cores 4 --software-deployment-method conda
 
All results are written to results/ (main report:
results/09_multiqc/multiqc_report.html). Logs are in logs/.
 