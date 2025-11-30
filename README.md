# A Python-based Pipeline for the Detection of Microsatellite Instability (MSI) from NGS Data

## 1. Introduction

This repository contains a Python-based analysis pipeline developed for the identification and quantification of microsatellite status using next-generation sequencing data. The algorithm processes aligned sequencing data in SAM/BAM format and detects sequence alterations within predefined microsatellite loci, enabling the determination of MSI status without reliance on commercial software packages.

The implementation is based on the methodological framework described in the corresponding doctoral thesis and was designed as a transparent analysis tool.

## 2. Objective

The primary objective of this project is to provide a computational workflow capable of:

+ Filtering and preprocessing aligned NGS reads

+ Reconstructing a reference sequence using CIGAR and MD tags

+ Identifying microsatellite regions characterized by repetitive nucleotide patterns

+ Detecting insertions, deletions and base substitutions within these regions

+ Quantifying mutation burden to classify microsatellite status

This approach offers a cost-efficient and transparant alternative to established software.

## 3. Methodological Overview
### 3.1 Input Data

The script operates on:

+ A BAM file containing aligned NGS reads

+ An Excel file defining genomic loci (chromosome and start positions) that correspond to microsatellite-containing genes

+ Each locus listed in the Excel file is evaluated independently

### 3.2 Read Extraction and Object Representation

The BAM file is converted into a SAM-like text representation using pysam.
Each line is parsed into an instance of the Genom class, which encapsulates:

+ CIGAR string

+ MD tag

+ Mapping quality (MAPQ)

+ Read flags

+ Sequence and soft-clipping information

This object-oriented structure enables consistent downstream parsing and comparison.

### 3.3 Filtering Criteria

A read is included in the analysis only if it satisfies all of the following:

+ MAPQ = 60

+ Primary alignment (no secondary or supplementary alignment flags)

+ Mapped (FLAG exclusion of unmapped reads)

+ Correct genomic origin, i.e. chromosome and start position match the panel file


### 3.4 Reference Sequence Reconstruction

To determine the microsatellite region, the pipeline attempts to obtain a reference sequence in the following order:

1. Reads with an unchanged MD tag
→ indicate perfect alignment to the reference genome

2. Reconstruction using CIGAR + MD tag
→ insertions are removed, soft-clipped regions are trimmed, mismatches are incorporated

If no consistent reference sequence can be derived, the analysis returns zero counts, preventing misclassification.

### 3.5 Microsatellite Detection

The reference sequence is scanned for repetitive patterns

Identified regions composed of ≥10 identical consecutive nucleotides represented microsatellite region relevant for MSI analysis.

### 3.6 Mutation Identification

For each read matching the genomic locus:

+ Insertion or deletion events within the microsatellite region are extracted from the CIGAR string

+ Base substitutions and deletions are extracted from the MD tag

Two types of mutation counts are produced:
 
+ Number of mutated reads

+ Total number of mutations (mutation burden) within the microsatellite regions


## 4. Output

Results are written into a new Excel sheet named "Auswertung", containing:

Chromosome and start position

Number of valid reads

Number of mutated reads

Mutations detected via MD tag

Mutations detected via CIGAR string

Total mutation burden


## 5. Installation
### 5.1 Dependencies

Install required Python packages: pysam 


## 6. Unit Tests

The repository includes a suite of dedicated test cases validating:

+ Insertions/deletions before microsatellites

+ Indels within microsatellite regions

+ Boundary effects at microsatellite start positions


## 7. License

No license specified.
