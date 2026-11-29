# Multiomics RNA-Sequencing Analysis of HCT116 Cells

An overview of the nf-core rnaseq pipeline (version 3.14) and the data analysis script to analyze RNA sequencing data

## Table of Contents
- [Dataset](#dataset)
- [nf-core rnaseq pipeline](#nf-core-rnaseq-pipeline)
- [SDSC Expanse Terminal](#sdsc-expanse-terminal)
  - [Environment setup](#environment-setup)
  - [FASTQ files](#fastq-files)
  - [Samplesheet](#samplesheet)
  - [Running the pipeline](#running-the-pipeline)
  - [Pipeline outputs](#pipeline-outputs)
  - [Troubleshooting](#troubleshooting)
- [Data Analysis Python Script Features](#data-analysis-python-script-features)
- [Prerequisites](#prerequisites)
- [Instructions](#instructions)
- [Usage](#usage)
- [Outputs](#outputs)
- [AI Disclaimer](#ai-disclaimer)
- [Acknowledgements](#acknowledgements)

## Dataset
- **Cell line:** HCT116 (human colorectal cancer)
- **Experiment:** TRF2 silencing (SILENCED) vs. control (CONTROL), 3 replicates each
- **Sequencing:** Illumina, paired-end, accessions SRR31362728–SRR31362733

| Sample     | SRA accession | Group    |
|------------|---------------|----------|
| CONTROL_1  | SRR31362728   | CONTROL  |
| CONTROL_2  | SRR31362729   | CONTROL  |
| CONTROL_3  | SRR31362730   | CONTROL  |
| SILENCED_1 | SRR31362731   | SILENCED |
| SILENCED_2 | SRR31362732   | SILENCED |
| SILENCED_3 | SRR31362733   | SILENCED |

## nf-core rnaseq pipeline
[nf-core/rnaseq](https://nf-co.re/rnaseq) (v3.14.0) is a Nextflow workflow that takes raw
FASTQ files through QC, alignment, quantification, and reporting, producing the gene
count matrix used by the analysis script.
<img width="2265" height="946" alt="image" src="https://github.com/user-attachments/assets/19825f52-13f0-4226-ba16-eec7490a82c5" />

**Settings used in this project (green path)**
- Reference genome: GRCh38
- Aligner / quantification: STAR + Salmon (`--aligner star_salmon`)
- Strandedness: `auto`
- Containers: Singularity

Run steps are in [SDSC Expanse Terminal](#sdsc-expanse-terminal).

## SDSC Expanse Terminal
The pipeline was run on the San Diego Supercomputer Center's Expanse cluster.

### Environment setup
1. Log in to Expanse (SSH or the Expanse Portal). Can be done via local machine as well.
3. Activate the conda environment containing Nextflow:
   ```bash
   conda activate nextflow_env
   ```
4. Set a Singularity cache directory (e.g., `nf_singularity_cache`) so containers are only pulled once.
5. Install modules for SRA toolkit and slurm

### FASTQ files
Download data using the SRA toolkit: 
```bash
prefetch SRR31362728
fasterq-dump SRR31362728
```
Raw reads are stored on Lustre at `/expanse/lustre/projects/<allocation>/<username>/sra_cache/sra`.
The pipeline expects compressed files, so if yours are plain `.fastq`:
```bash
cd /expanse/lustre/projects/<allocation>/<username>/sra_cache/sra
gzip *.fastq
```

### Samplesheet
Create `samplesheet.csv` with one row per sample:
```csv
sample,fastq_1,fastq_2,strandedness,seq_platform
CONTROL_1,<path>/SRR31362728_1.fastq.gz,<path>/SRR31362728_2.fastq.gz,auto,ILLUMINA
CONTROL_2,<path>/SRR31362729_1.fastq.gz,<path>/SRR31362729_2.fastq.gz,auto,ILLUMINA
CONTROL_3,<path>/SRR31362730_1.fastq.gz,<path>/SRR31362730_2.fastq.gz,auto,ILLUMINA
SILENCED_1,<path>/SRR31362731_1.fastq.gz,<path>/SRR31362731_2.fastq.gz,auto,ILLUMINA
SILENCED_2,<path>/SRR31362732_1.fastq.gz,<path>/SRR31362732_2.fastq.gz,auto,ILLUMINA
SILENCED_3,<path>/SRR31362733_1.fastq.gz,<path>/SRR31362733_2.fastq.gz,auto,ILLUMINA
```
### Expanse configuration file
Create expanse.config:
```bash
singularity {
  enabled    = true
  autoMounts = true
  cacheDir   = '/expanse/lustre/projects/[allocation]/[username]/nf_singularity_cache'
}
process {
  executor       = 'slurm'
  queue          = 'shared'
  clusterOptions = '-A gtw111 --constraint=lustre --nodes=1 --ntasks-per-node=1'
  // cap what any single task can request so Slurm doesn't reject jobs
  resourceLimits = [ cpus: 32, memory: 120.GB, time: 48.h ]
}
executor {
  queueSize         = 10
  submitRateLimit   = '5 sec'
  pollInterval      = '30 sec'
}
```
### Running the pipeline
Submit through SLURM rather than running on the login node.
```bash
#!/bin/bash
#SBATCH -p shared
#SBATCH -A <allocation>
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH -t 48:00:00
#SBATCH -J rnaseq_head
#SBATCH -o rnaseq_head.%j.out
#SBATCH -e rnaseq_head.%j.err
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --constraint=lustre

module purge
module load slurm cpu singularitypro/4.1.2 anaconda3/2021.05/q4munrg
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /expanse/lustre/projects/<allocation>/<username>/envs/nextflow_env
export PATH="$HOME/bin:$PATH"

export NXF_OPTS='-Xms1g -Xmx4g'
export NXF_SINGULARITY_CACHEDIR=/expanse/lustre/projects/<allocation>/<username>/nf_singularity_cache
export NXF_WORK=/expanse/lustre/projects/<allocation>/<username>/nf_work

nextflow run nf-core/rnaseq -r 3.14.0 \
  -profile singularity \
  --input /home/<username>/samplesheet.csv \
  --outdir /expanse/lustre/projects/<allocation>/<username>/rnaseq_results \
  --aligner star_salmon \
  --genome GRCh38 \
  --max_cpus 16 \
  --max_memory '60.0GB' \
  -c expanse.config \
  -resume
```
Submit with `sbatch run_rnaseq.sh`. Add `-resume` to restart a failed run.

### Pipeline outputs
- `results/star_salmon/salmon.merged.gene_counts.tsv`: input for the analysis script below
- `results/multiqc/`: QC report

Copy the counts file to your local machine (`scp` or `rsync`) before running the Python script.

### Troubleshooting
- **`Cannot run program "sbatch"`**: Nextflow can't find SLURM. Launch it from an Expanse shell or inside an `sbatch` job, not from a launcher/container without SLURM on the PATH.

### Copying results
`scp`/`rsync` the gene counts file to your local machine before running the Python script.

## Data Analysis Python Script Features
- `config.yaml` file that is easily modifiable for a user's own dataset
- `rnaseq_data_analysis.py` script that:
   - Runs a differential expression analysis (PyDESeq2)
   - Outputs a PCA plot, heatmap, volcano plot, and GSEA top-term and enrichment curve plots
   - Saves all plots automatically as PNG files

## Prerequisites
Install the required libraries:

```bash
pip install numpy pandas scikit-learn matplotlib seaborn pyyaml pydeseq2 gseapy
```

You will also need:
- A `salmon.merged.gene_counts.tsv` file from the nf-core/rnaseq pipeline run earlier
- (Recommended) PyCharm as the IDE, which makes it easier to modify script parameters

## Instructions
1. Clone the repository to your local machine:
   ```bash
   git clone https://github.com/ssriniv29/Multiomics-RNA-Sequencing-Analysis-of-HCT116-cells.git
   ```
2. Navigate into the project directory:
   ```bash
   cd Multiomics-RNA-Sequencing-Analysis-of-HCT116-cells
   ```
3. Install the required dependencies (see [Prerequisites](#prerequisites)).
4. Edit `config.yaml` to match your dataset:
   - Path to your gene counts file (`salmon.merged.gene_counts.tsv`)
   - Path for the DESeq2 results file
   - Sample groups (e.g., `CONTROL` and `SILENCED`) and their sample IDs
   - Plot colors, volcano plot settings, and heatmap settings
   - Other various parameter adjustments
5. Set the PyCharm script parameter to `--config [your_config_name].yaml`

## Usage
Run the script using this command:
```bash
python rnaseq_data_analysis.py --config [your_custom_name]_config.yaml
```
There are individual scripts pertaining to each analysis type under the folder "Analysis codes for each data figure". These are unused individual scripts but they may be useful to understand how each analysis figure is generated. 

## Output Overview
The differential expression output will be saved as a .csv file while all plots are saved automatically as PNG files: PCA, volcano, heatmap, GSEA top terms, and GSEA enrichment curve.

### Differential Expression (PyDeSeq2)
Statistically compares gene counts between SILENCED and CONTROL samples to identify which genes are significantly up- or down-regulated after TRF2 silencing, reporting a log2 fold change and adjusted p-value for each gene.
<img width="1084" height="734" alt="image" src="https://github.com/user-attachments/assets/fc15dc8f-1f83-48bd-85ed-4b572d2c5cee" />


### PCA plot
Shows how similar your samples are overall by reducing thousands of genes to a few axes, so you can see whether replicates cluster together and CONTROL separates from SILENCED.
<img width="2700" height="1800" alt="image" src="https://github.com/user-attachments/assets/62153ee9-df67-44df-b673-bc8e50d6f8f5" />

### Heatmap
Displays the expression levels of the top differentially expressed genes across all samples, revealing which genes go up or down in each group and how consistent the pattern is between replicates.
<img width="3600" height="3000" alt="image" src="https://github.com/user-attachments/assets/bc4aa524-6d48-4aa2-8ae1-2655ef51c8b1" />

### Volcano plot
Plots each gene's log2 fold change against its statistical significance, so genes that are both strongly changed and significant stand out at the top left and right.
<img width="2400" height="1800" alt="image" src="https://github.com/user-attachments/assets/3f44ec8c-79eb-421c-a875-d129ca0e8665" />

### GSEA plot
Tests whether predefined gene sets (such as biological pathways) are collectively enriched among the up- or down-regulated genes, showing which biological processes are affected by TRF2 silencing.
<img width="2622" height="1696" alt="image" src="https://github.com/user-attachments/assets/a55ed3c1-d37f-4d95-bbef-01878a93fdfd" /> 
<img width="1307" height="1551" alt="image" src="https://github.com/user-attachments/assets/8386a7de-a9a9-4e52-83f9-7e8db2ae599c" />

## AI Disclaimer
Portions of the code in this repository were generated or refined with the assistance of AI tools (e.g., GitHub Copilot, Claude, ChatGPT). All AI-assisted outputs have been reviewed, tested, and verified by human maintainers for accuracy and functionality. The project creator takes full accountability for the codebase. Always be aware of AI hallucinations.

## Acknowledgement
The creator of this pipeline would like to acknowledge this specific paper for the information and dataset:
Dinami, R., Petti, E., Ostano, P., Iachettini, S., Rizzo, A., Maresca, C., Zizza, P., Di Vito, S., Porru, M., D’Angelo, C., Sibilio, P., De Nicola, F., Russo, R., Di Benedetto, A., Palange, A., Fanciulli, M., Chambery, A., Gilson, E., & Biroccio, A. (2025). Multi-omics analyses integration reveals a novel TRF2-miR-181a-5p-S100A10 regulatory axis in colon cancer. Cellular & Molecular Biology Letters, 30(1), 121. https://doi.org/10.1186/s11658-025-00813-8
