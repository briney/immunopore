# ImmunoPore

End-to-end analysis of Oxford Nanopore adaptive sampling data targeting human immune loci.

## Overview

ImmunoPore processes basecalled Nanopore adaptive sampling data through five pipeline stages to produce annotated, polished assemblies of human immune loci with novel allele calls and comprehensive QC metrics.

### Target Loci

| Locus | Chromosome | Description |
|---|---|---|
| IGH | 14q32.33 | Immunoglobulin heavy chain |
| IGK | 2p11.2 | Immunoglobulin kappa chain |
| IGL | 22q11.2 | Immunoglobulin lambda chain |
| TRA/TRD | 14q11.2 | T-cell receptor alpha/delta |
| TRB | 7q34 | T-cell receptor beta |
| TRG | 7p14 | T-cell receptor gamma |
| HLA | 6p21.3 | Major histocompatibility complex |
| KIR | 19q13.4 | Killer immunoglobulin-like receptors |
| FCGR | 1q23.3 | Fc gamma receptors |
| FCAR/FCER | 19q13/1q23 | Fc alpha/epsilon receptors |

## Installation

```bash
pip install immunopore
```

External tools are required:

```bash
conda create -n immunopore -c bioconda -c conda-forge \
    minimap2>=2.28 samtools>=1.20 flye>=2.9.3 medaka>=1.11 \
    igblast>=1.22 mosdepth>=0.3.8 whatshap>=2.1 liftoff>=1.6
```

Verify with:

```bash
immunopore check-tools
```

## Quick Start

```bash
# Full pipeline
immunopore run reads.bam -s samples.yaml -o results/ -r GRCh38.fa

# QC only
immunopore qc reads.fastq -o qc_results/
```
