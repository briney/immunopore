# ImmunoPore

End-to-end analysis of Oxford Nanopore adaptive sampling data targeting human immune loci.

## Target Loci

IGH, IGK, IGL, TRA/TRD, TRB, TRG, HLA, KIR, FCGR, FCAR, FCER

## Installation

```bash
# Install the Python package
pip install immunopore

# Install external tools (conda recommended)
conda create -n immunopore -c bioconda -c conda-forge \
    minimap2>=2.28 samtools>=1.20 flye>=2.9.3 medaka>=1.11 \
    igblast>=1.22 mosdepth>=0.3.8 whatshap>=2.1 liftoff>=1.6

# Verify installation
immunopore check-tools
```

## Quick Start

```bash
# Full pipeline
immunopore run reads.bam -s samples.yaml -o results/ -r GRCh38.fa

# QC only
immunopore qc reads.fastq -o qc_results/

# Assemble specific loci
immunopore assemble aligned.bam -l IGH -l HLA -o assemblies/

# Novel allele detection
immunopore find-novel assemblies/ --imgt-db imgt/ -o novel_alleles/

# Database setup
immunopore setup-databases -o databases/
```

## Pipeline Stages

1. **QC & Filtering** — Read statistics, length/quality filtering, error correction
2. **Alignment** — Reference alignment, per-locus read extraction, haplotype phasing
3. **Assembly** — Per-locus de novo assembly, polishing, reference-guided scaffolding
4. **Annotation** — Gene annotation, Ig/TCR V/D/J classification, HLA typing, KIR haplotyping, novel allele detection
5. **Reporting** — Coverage metrics, interactive HTML reports, AIRR-compliant export

## Documentation

- [Pipeline overview](docs/pipeline.md)
- [Configuration reference](docs/configuration.md)
- [Output formats](docs/outputs.md)
- [Novel allele detection](docs/novel_alleles.md)

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check src/
```

## License

MIT
