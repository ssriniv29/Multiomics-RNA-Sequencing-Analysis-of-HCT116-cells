# Multiomics RNA-Sequencing Analysis of HCT116 Cells

A data analysis script that runs differential expression and downstream visualization on RNA-seq data from an nf-core/rnaseq pipeline (TRF2-silenced vs. control HCT116 cells).

## Table of Contents
- [Features](#features)
- [Prerequisites](#prerequisites)
- [Instructions](#instructions)
- [Usage](#usage)
- [Outputs](#outputs)

## Features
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

## Output 
All plots are saved automatically as PNG files: PCA, volcano, heatmap, GSEA top terms, and GSEA enrichment curve.

## AI Disclaimer
This code has been modified by the use of generative AI and verified by human observation and testing. Always be aware of 
AI hallucinations.
