# hamboogir
# CRISPRi Flux Optimizer

Computational Identification of CRISPRi Knockdown Targets in *Mycobacterium tuberculosis* via Genome Scanning and Flux Balance Analysis

## Overview

CRISPRi Flux Optimizer is a computational biology pipeline developed to identify and prioritize CRISPR interference (CRISPRi) targets in *Mycobacterium tuberculosis* (H37Rv). The workflow combines genome-wide sgRNA discovery with genome-scale metabolic modeling to evaluate the impact of gene knockdowns on cellular metabolism.

The pipeline integrates:

* Genome sequence analysis using Biopython
* Automated sgRNA candidate identification
* Promoter scanning and PAM site detection
* Gene-model reconciliation using locus tags
* Flux Balance Analysis (FBA) using COBRApy
* Target ranking based on metabolic impact and growth cost

The objective is to identify genes whose knockdown significantly alters metabolic flux while minimizing biomass reduction.

---

## Biological Motivation

Tuberculosis remains one of the leading infectious causes of death worldwide. The emergence of multidrug-resistant and extensively drug-resistant strains highlights the need for novel therapeutic strategies.

CRISPR interference (CRISPRi) has become an important tool for functional genomics and target validation in *M. tuberculosis*. However, experimentally screening thousands of genes is expensive and time-consuming.

This project provides an in silico framework for prioritizing candidate CRISPRi targets before experimental validation.

---

## Workflow

1. Download the *M. tuberculosis* H37Rv reference genome and annotation files.
2. Extract promoter regions upstream of metabolic genes.
3. Identify NGG PAM sites suitable for CRISPRi targeting.
4. Filter sgRNA candidates based on:

   * GC content (40–70%)
   * Absence of TTTT transcription termination motifs
5. Map genomic genes to the iEK1008 genome-scale metabolic model.
6. Simulate single-gene knockdowns using COBRApy.
7. Measure:

   * Biomass flux change
   * Succinate flux change
8. Rank targets using a metabolic impact score.

---

## Data Sources

### Genome Data

* *Mycobacterium tuberculosis* H37Rv
* NCBI Assembly: GCF_000195955.2

### Genome Annotation

* NCBI GFF3 annotation

### Metabolic Model

* iEK1008 Genome-Scale Metabolic Model
* BiGG Models Database

---

## Key Results

* 4,506 genes scanned from the H37Rv genome
* 1,008 metabolic genes identified in the metabolic model
* 847 metabolic genes yielded valid sgRNA candidates
* Automated FBA knockdown simulations completed for all candidate genes

Top-ranked targets included:

* mmsB (Rv0751c)
* echA9 (Rv1071c)
* dprE1 (Rv3790)
* dprE2 (Rv3791)

The recovery of dprE1 and dprE2, established anti-tuberculosis drug targets, provides biological validation of the workflow.

---

## Technologies Used

* Python
* Biopython
* COBRApy
* Pandas
* NumPy
* Matplotlib

---

## Repository Structure

```text
CRISPRi-Flux-Optimizer/
│
├── data/
├── scripts/
├── results/
├── figures/
├── report/
├── requirements.txt
└── README.md
```

---

## Citation

If you use this work, please cite:

Halder, S. (2026). *CRISPRi Flux Optimizer: Computational Identification of CRISPRi Knockdown Targets in Mycobacterium tuberculosis via Genome Scanning and Flux Balance Analysis.*

---

## Author

**Sampriti Halder**

B.Tech Biotechnology
School of Bio Sciences and Technology
VIT Vellore

Independent Computational Biology Project (2026)
