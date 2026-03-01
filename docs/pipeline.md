# Pipeline Overview

ImmunoPore processes Nanopore adaptive sampling data through five stages.

## Stage 1: QC, Filtering, and Demultiplexing

```bash
immunopore qc reads.fastq -o qc_results/
```

- Computes per-read statistics (length, quality, N50)
- Filters by minimum/maximum length and quality thresholds
- Handles barcode demultiplexing via sample sheets
- Optional error correction (HERRO for GPU, Canu fallback)
- Generates interactive Plotly QC plots

## Stage 2: Alignment and Locus Extraction

- Aligns reads to GRCh38 with minimap2 (`map-ont`, `--eqx`, `--secondary=no`)
- Extracts reads per target locus with configurable flank padding
- Phases haplotypes using WhatsHap for diploid resolution

## Stage 3: Per-Locus Assembly

```bash
immunopore assemble aligned.bam -l IGH -o assemblies/
```

- De novo assembly with Flye (`--nano-hq`) or Hifiasm (duplex)
- Medaka polishing with basecaller-specific models
- Reference-guided scaffolding for fragmented assemblies

## Stage 4: Annotation

```bash
immunopore annotate assemblies/ -o annotations/ --germline-db imgt/
immunopore find-novel assemblies/ --imgt-db imgt/ -o novel/
```

- **General gene annotation** via Liftoff (GENCODE transfer)
- **Ig/TCR V/D/J annotation** via IgBLAST with RSS scoring and functional classification
- **Novel allele detection** with confidence scoring and provisional naming
- **HLA typing** from full-length assemblies against IPD-IMGT/HLA
- **KIR haplotyping** with gene content analysis (A/B classification)
- **Fc receptor annotation** with known functional variant calling

## Stage 5: Reporting

- Coverage metrics via mosdepth
- Interactive HTML reports with Plotly
- AIRR Schema v1.4 compliant gene segment tables
- Machine-readable JSON exports
- Cross-sample summary TSV
