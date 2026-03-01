# ImmunoPore: Nanopore Adaptive Sampling Immune Loci Analysis Pipeline

## Technical Design Document

---

## 1. Overview & Scope

**ImmunoPore** is a Python package for end-to-end analysis of Oxford Nanopore adaptive sampling data targeting human immune loci: immunoglobulin heavy/light chain loci (IGH, IGK, IGL), T-cell receptor loci (TRA, TRB, TRG, TRD), MHC class I/II (HLA), killer immunoglobulin-like receptors (KIR), and Fc receptors (FCGR, FCAR, FCER). The pipeline takes basecalled FASTQ/BAM as input and produces annotated, polished assemblies with novel allele calls and comprehensive QC metrics.

### Target Loci

| Locus Family | Chromosomal Region | Approx. Size | Key Challenges |
|---|---|---|---|
| IGH | 14q32.33 | ~1.25 Mb | Highly repetitive V segments, somatic rearrangement in B cells |
| IGK | 2p11.2 | ~1.8 Mb | Proximal/distal V clusters, inverted segments |
| IGL | 22q11.2 | ~1.0 Mb | Tandem V-J cassettes |
| TRA/TRD | 14q11.2 | ~1.0 Mb | TRD nested within TRA |
| TRB | 7q34 | ~0.6 Mb | Two D-J-C clusters |
| TRG | 7p14 | ~0.2 Mb | Smallest TCR locus |
| HLA | 6p21.3 | ~3.6 Mb | Extreme polymorphism, class I + II + III |
| KIR | 19q13.4 | ~0.15–0.35 Mb | Extensive haplotype-level CNV |
| FCGR | 1q23.3 | ~0.3 Mb | Paralogous gene family, CNV in FCGR3A/3B |
| FCAR/FCER | 19q13.42 / 1q23 | Variable | Less characterized structurally |

---

## 2. Architecture

```
immunopore/
├── pyproject.toml
├── src/
│   └── immunopore/
│       ├── __init__.py
│       ├── cli.py                    # Click CLI entry point
│       ├── config.py                 # Pipeline configuration & defaults
│       ├── models.py                 # Pydantic data models
│       │
│       ├── qc/
│       │   ├── __init__.py
│       │   ├── stats.py              # Read-level QC statistics
│       │   ├── filtering.py          # Length/quality filtering
│       │   ├── demux.py              # Barcode demultiplexing
│       │   └── error_correction.py   # ONT error correction wrapper
│       │
│       ├── alignment/
│       │   ├── __init__.py
│       │   ├── mapping.py            # Reference alignment (minimap2)
│       │   ├── locus_extraction.py   # Extract reads per target locus
│       │   └── phasing.py            # Haplotype phasing of reads
│       │
│       ├── assembly/
│       │   ├── __init__.py
│       │   ├── assembler.py          # Per-locus assembly orchestration
│       │   ├── polishing.py          # Medaka polishing wrapper
│       │   └── scaffolding.py        # Reference-guided scaffolding
│       │
│       ├── annotation/
│       │   ├── __init__.py
│       │   ├── gene_annotation.py    # General gene annotation (liftover)
│       │   ├── ig_tcr.py             # Ig/TCR V/D/J annotation & novel allele detection
│       │   ├── hla.py                # HLA typing from assemblies
│       │   ├── kir.py                # KIR haplotype annotation
│       │   └── fcr.py                # Fc receptor annotation
│       │
│       ├── novel_alleles/
│       │   ├── __init__.py
│       │   ├── detector.py           # Novel allele detection engine
│       │   ├── validator.py          # Validation & confidence scoring
│       │   └── nomenclature.py       # Provisional naming per IMGT conventions
│       │
│       ├── reporting/
│       │   ├── __init__.py
│       │   ├── metrics.py            # Assembly & coverage metrics
│       │   ├── summary.py            # Per-sample summary generation
│       │   └── export.py             # Output formatters (TSV, JSON, HTML)
│       │
│       └── utils/
│           ├── __init__.py
│           ├── external.py           # Subprocess wrappers & tool verification
│           ├── io.py                 # FASTQ/BAM/FASTA I/O helpers
│           ├── references.py         # Reference genome & database management
│           └── parallel.py           # Parallelization utilities
│
├── tests/
│   ├── conftest.py
│   ├── test_qc/
│   ├── test_assembly/
│   ├── test_annotation/
│   └── test_integration/
│
├── configs/
│   ├── default.yaml                  # Default pipeline parameters
│   └── loci.yaml                     # Locus coordinates & metadata
│
└── docs/
    ├── index.md
    └── pipeline.md
```

---

## 3. Python Packaging & Tooling

### 3.1 Build System

```toml
# pyproject.toml
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "immunopore"
version = "0.1.0"
requires-python = ">=3.11"
dependencies = [
    "click>=8.1",
    "pydantic>=2.0",
    "pysam>=0.22",
    "polars>=1.0",
    "biopython>=1.83",
    "pyyaml>=6.0",
    "rich>=13.0",           # Progress bars, tables, logging
    "plotly>=5.0",          # Interactive QC plots
]

[project.optional-dependencies]
dev = [
    "pytest>=8.0",
    "pytest-cov",
    "ruff",
    "mypy",
    "pre-commit",
]

[project.scripts]
immunopore = "immunopore.cli:main"

[tool.hatch.build.targets.wheel]
packages = ["src/immunopore"]

[tool.ruff]
line-length = 100
target-version = "py311"

[tool.mypy]
python_version = "3.11"
strict = true
```

### 3.2 Key Design Decisions

- **Polars over Pandas** for tabular data — faster, more memory-efficient, better API for large-scale stats aggregation.
- **Pydantic v2 models** for all structured data (read records, assembly results, allele calls) — validation, serialization, schema generation.
- **Rich** for CLI output — progress bars, formatted tables, structured logging.
- **pysam** for all BAM/CRAM/VCF interactions — wraps htslib, well-maintained.
- **subprocess wrappers** for external tools — with version checking, stderr capture, and retry logic.

---

## 4. External Tool Dependencies

All external tools are called via subprocess with a unified wrapper (`utils/external.py`) that handles path resolution, version verification, and error capture.

| Tool | Purpose | Stage | Notes |
|---|---|---|---|
| **minimap2** | Read-to-reference alignment | Alignment | `-ax map-ont` for initial mapping; `-ax asm20` for contig alignment |
| **samtools** | BAM manipulation | Throughout | Sort, index, depth, stats |
| **Dorado** (optional) | Demultiplexing, basecalling | QC | If re-demux needed from pod5; otherwise FASTQ input assumed |
| **HERRO** | ONT read error correction | QC | Best current ONT simplex correction; requires GPU. Fallback: **Canu -correct** |
| **Flye** | De novo assembly | Assembly | `--nano-hq` for SUP/duplex reads, `--nano-raw` for older. Best for structural completeness of these loci |
| **Hifiasm** (alt) | De novo assembly | Assembly | If duplex reads available (effectively HiFi-like quality) |
| **Medaka** | Assembly polishing | Assembly | ONT-model-aware polishing; critical for reducing residual indel errors |
| **Liftoff** | Gene annotation liftover | Annotation | Lift GRCh38 gene models onto assemblies |
| **IgBLAST** | V/D/J annotation | Annotation | NCBI tool, gold standard for Ig/TCR gene segment identification |
| **minimap2 + paftools** | Variant calling from assembly | Novel alleles | Assembly-to-reference alignment for allele-level variant detection |
| **WhatsHap** | Read-backed phasing | Alignment | Phase heterozygous variants → separate haplotype-specific read sets |
| **mosdepth** | Fast coverage calculation | Reporting | Per-locus coverage depth histograms |

### Tool Version Verification

```python
# utils/external.py (conceptual)
@dataclass
class ExternalTool:
    name: str
    command: str
    min_version: str
    version_flag: str = "--version"
    required: bool = True

    def check(self) -> ToolStatus:
        """Verify tool is installed and meets minimum version."""
        ...

REQUIRED_TOOLS = [
    ExternalTool("minimap2", "minimap2", "2.28"),
    ExternalTool("samtools", "samtools", "1.20"),
    ExternalTool("flye", "flye", "2.9.3"),
    ExternalTool("medaka", "medaka", "1.11"),
    ExternalTool("igblastn", "igblastn", "1.22"),
    ExternalTool("mosdepth", "mosdepth", "0.3.8"),
    ExternalTool("whatshap", "whatshap", "2.1"),
]
```

---

## 5. Pipeline Stages — Detailed Design

### 5.1 Stage 1: QC, Filtering & Demultiplexing

**Input:** Basecalled FASTQ or unaligned BAM (from Dorado/MinKNOW).

#### 5.1.1 Read-Level QC Stats

Compute per-read metrics using pysam (for BAM) or direct FASTQ parsing:

- Read length distribution
- Mean/median Phred quality
- Per-base quality profile
- N50/N90 of read lengths
- Estimated throughput per barcode
- Channel-level yield (from BAM tags if available)

Store as Polars DataFrames. Generate summary plots via Plotly (length histograms, quality heatmaps, yield-over-time if sequencing_summary.txt is available).

#### 5.1.2 Barcode Demultiplexing

Two modes:

1. **Pre-demuxed input:** User provides per-barcode FASTQ files (most common if Dorado/Guppy already ran). Just validate and catalog.
2. **Re-demultiplexing:** Call `dorado demux` on unaligned BAM. Useful if re-classifying with updated barcode kits.

Assign reads to sample IDs via a user-provided sample sheet (YAML/CSV mapping barcode → sample name + metadata).

```yaml
# sample_sheet.yaml
samples:
  - name: "donor_001"
    barcode: "barcode01"
    metadata:
      tissue: "PBMC"
      ethnicity: "EUR"
  - name: "donor_002"
    barcode: "barcode02"
    metadata:
      tissue: "PBMC"
      ethnicity: "AFR"
```

#### 5.1.3 Read Filtering

Filter reads using pysam/BioPython (no external dependency needed):

- Minimum read length (default: 1 kb for adaptive sampling reads; configurable per locus)
- Minimum mean quality (default: Q10 for raw, Q20 for SUP basecalls)
- Maximum read length (remove chimeras/concatenated reads; default: 200 kb)
- Adapter/chimera detection: flag reads with internal adapter sequences (simple k-mer scan or minimap2 self-alignment)

#### 5.1.4 Error Correction

**Primary: HERRO** (https://github.com/lbcb-sci/herro)

HERRO is the current state-of-the-art for ONT simplex read error correction. It uses a deep learning model trained on ONT error profiles and achieves Q30+ corrected reads from Q20 simplex input. Requires GPU.

```python
def run_herro(input_fastq: Path, output_fastq: Path, threads: int, model: str) -> CorrectionStats:
    """
    Run HERRO error correction.
    Falls back to overlap-based correction (Canu) if GPU unavailable.
    """
    cmd = [
        "herro", "inference",
        "--read-alns", str(overlap_paf),
        "--reads", str(input_fastq),
        "--model", model,
        "--out-fastq", str(output_fastq),
        "--threads", str(threads),
    ]
    ...
```

**Fallback: Canu -correct**

For systems without GPU, use Canu's overlap-based correction:

```
canu -correct -nanopore <reads.fq> genomeSize=10m ...
```

**Decision logic:**

```
if duplex_reads:
    skip_correction()  # Already high quality (~Q30)
elif gpu_available and herro_installed:
    run_herro()
else:
    run_canu_correct()
```

**Post-correction QC:** Re-run quality stats on corrected reads, report identity gain.

---

### 5.2 Stage 2: Alignment & Locus Extraction

#### 5.2.1 Reference Alignment

Align all (corrected) reads to GRCh38 + decoy/alt contigs using minimap2:

```
minimap2 -ax map-ont --secondary=no -t {threads} \
    --eqx -Y \
    GRCh38_with_decoys.fa reads.fq.gz | \
    samtools sort -@ {threads} -o aligned.bam
```

Key flags:
- `--eqx`: CIGAR uses =/X instead of M — critical for accurate mismatch counting
- `-Y`: Use soft clipping for supplementary alignments
- `--secondary=no`: One primary alignment per read (supplementary still reported for split reads spanning structural variants)

#### 5.2.2 Locus-Specific Read Extraction

Extract reads mapping to each target locus using predefined BED coordinates:

```yaml
# loci.yaml — GRCh38 coordinates
loci:
  IGH:
    chrom: chr14
    start: 105586437
    end: 106879844
    description: "Immunoglobulin heavy chain locus"
    subloci:
      IGHV: [105586437, 106368585]
      IGHD: [106368586, 106410428]
      IGHJ: [106410429, 106505099]
      IGHC: [106505100, 106879844]
  # ... etc for all loci
```

Use `pysam.AlignmentFile.fetch()` with padding (default: 50 kb flanks) to capture reads at locus boundaries. Also extract unmapped reads and reads with supplementary alignments spanning loci (important for structural variant detection at IGH/IGK where inversions are common).

#### 5.2.3 Haplotype Phasing

For diploid samples, phase reads before assembly to produce haplotype-resolved assemblies:

1. **Call variants** from aligned reads using a simple pileup-based approach (or Clair3 for higher accuracy).
2. **Phase with WhatsHap:**
   ```
   whatshap phase --reference GRCh38.fa variants.vcf aligned.bam -o phased.vcf
   whatshap haplotag --reference GRCh38.fa phased.vcf aligned.bam -o haplotagged.bam
   ```
3. **Split reads by haplotype tag** (HP:i:1 vs HP:i:2) → two read sets per locus per sample.

This is critical for:
- **HLA**: Resolving heterozygous HLA types to full-length phased alleles
- **KIR**: Separating two structurally divergent haplotypes
- **IGH/IGK/IGL**: Resolving allelic differences in germline V/D/J segments

Reads that cannot be phased are assigned to both haplotypes (or assembled separately as "unphased").

---

### 5.3 Stage 3: Per-Locus Assembly

#### 5.3.1 Assembly Strategy

Assemble each (locus × haplotype × sample) combination independently. This is a targeted assembly problem with moderate complexity.

**Primary assembler: Flye**

Flye is well-suited here because:
- Designed for ONT data with appropriate error models
- Handles repetitive regions well (critical for V gene tandem arrays)
- Produces contiguous assemblies from moderate coverage
- `--nano-hq` mode for SUP/corrected reads

```python
def assemble_locus(
    reads: Path,
    output_dir: Path,
    genome_size: str,
    read_type: Literal["nano-raw", "nano-hq", "nano-corr"],
    threads: int = 8,
    min_overlap: int = 3000,
) -> AssemblyResult:
    cmd = [
        "flye",
        f"--{read_type}", str(reads),
        "--out-dir", str(output_dir),
        "--genome-size", genome_size,
        "--threads", str(threads),
        "--min-overlap", str(min_overlap),
    ]
    ...
```

**Genome size estimates per locus** (from loci.yaml): Flye uses this for coverage estimation. For haploid assembly of a single haplotype, use the expected locus size.

**Alternative: Hifiasm** for duplex reads:
```
hifiasm -o asm --ont reads.fq.gz -t {threads}
```

#### 5.3.2 Assembly Polishing

Polish Flye assemblies with Medaka using the appropriate basecalling model:

```
medaka_polish -i reads.fq.gz -d assembly.fasta \
    -o polished.fasta -m {medaka_model} -t {threads}
```

Model selection (automated based on basecaller info in BAM header or user config):
- `r1041_e82_400bps_sup_v5.0.0` for R10.4.1 SUP
- etc.

**Optional second round:** If corrected reads were used for assembly, also map raw reads back and run Medaka again for maximum quality.

#### 5.3.3 Reference-Guided Scaffolding

For fragmented assemblies (multiple contigs per locus), use reference-guided scaffolding:

1. Align contigs to GRCh38 locus region: `minimap2 -ax asm20`
2. Order and orient contigs based on reference coordinates
3. Insert estimated gap sizes between contigs
4. Output scaffolded FASTA with gap annotations

This is implemented in Python using minimap2 PAF output parsing — no external scaffolder needed for this targeted use case.

---

### 5.4 Stage 4: Annotation

#### 5.4.1 General Gene Annotation (Liftoff)

Transfer GRCh38 GENCODE gene models onto each assembled contig:

```
liftoff -g gencode.gff3 -o lifted.gff3 \
    -u unmapped.txt \
    assembly.fasta GRCh38.fasta
```

This provides a baseline annotation of all genes in each locus (constant region genes, non-Ig/TCR genes within the loci, regulatory elements).

#### 5.4.2 Ig/TCR V/D/J Annotation

This is the most complex and novel part of the pipeline. The goal is to annotate all V, D, and J gene segments in the assembled contigs, classify them (functional, ORF, pseudogene), and detect novel alleles.

**Step 1: Gene segment identification via IgBLAST**

Extract candidate gene segment regions from the assembly using a two-pass approach:

1. **Coarse pass:** Align known IMGT germline sequences (all V, D, J for the relevant locus) to the assembly using minimap2 (`-ax splice --splice-flank=no`). This identifies approximate locations of all gene segments, including potentially novel ones with divergent sequences.

2. **Fine-grained annotation:** Extract each candidate region (with flanks) and run IgBLAST:
   ```
   igblastn -query candidate_segments.fasta \
       -germline_db_V IMGT_V.fasta \
       -germline_db_D IMGT_D.fasta \
       -germline_db_J IMGT_J.fasta \
       -organism human \
       -outfmt 19 \  # AIRR TSV format
       -num_alignments_V 5
   ```

**Step 2: RSS (Recombination Signal Sequence) identification**

Scan flanking regions of each identified gene segment for canonical RSS motifs:
- V segments: 3' RSS (23-RSS for IGH V, 12-RSS for IGK/IGL V)
- D segments: 5' and 3' RSS (12-RSS both sides for IGH D)
- J segments: 5' RSS (23-RSS for IGH J, 12-RSS for IGK/IGL J)

Use position weight matrices (PWMs) derived from known functional RSS sequences. Score each candidate RSS and use this for functional classification.

```python
@dataclass
class RSSAnnotation:
    heptamer: str          # Canonical: CACAGTG
    spacer_length: int     # 12 or 23 bp
    nonamer: str           # Canonical: ACAAAAACC
    heptamer_score: float  # PWM score
    nonamer_score: float
    spacer_quality: float  # Conservation score
    rss_type: Literal["12-RSS", "23-RSS"]
```

**Step 3: Functional classification**

Classify each gene segment:
- **Functional (F):** Open reading frame intact, conserved splice sites (V), canonical RSS with good scores, conserved anchor residues (Cys23 in V, Trp/Phe118 in J)
- **ORF:** Open reading frame intact but defects in regulatory elements or non-canonical RSS
- **Pseudogene (P):** Frameshifts, stop codons, or missing RSS

#### 5.4.3 Novel Allele Detection

**This is the core scientific output of the pipeline.** The `novel_alleles/` subpackage handles this.

**Detection strategy:**

1. **Align assembly gene segments to IMGT reference alleles:**
   For each annotated V/D/J segment, align to the full IMGT germline database. If the best match has mismatches, this is a candidate novel allele.

2. **Classify the novelty:**
   ```python
   class NoveltyLevel(Enum):
       KNOWN = "known"                          # Exact match to IMGT allele
       NOVEL_ALLELE = "novel_allele"            # New allele of known gene (≥1 SNV/indel)
       NOVEL_GENE = "novel_gene"                # New gene (no close match in IMGT)
       STRUCTURAL_VARIANT = "structural_variant" # CNV, deletion, insertion of gene segments
   ```

3. **Validation criteria (confidence scoring):**

   | Criterion | Weight | Description |
   |---|---|---|
   | Assembly quality | High | Local QC (no low-coverage regions, no ambiguous bases) |
   | Read support | High | ≥10 reads spanning the variant position(s), consistent across reads |
   | Haplotype consistency | High | Variant appears on exactly one haplotype (heterozygous) or both (homozygous) |
   | RSS integrity | Medium | Functional RSS present and scored |
   | Coding frame | Medium | ORF intact for functional classification |
   | Population frequency | Low | Cross-reference against known population databases (optional) |

   ```python
   @dataclass
   class NovelAlleleCall:
       gene: str                     # e.g., "IGHV1-69"
       closest_imgt_allele: str      # e.g., "IGHV1-69*01"
       novelty_level: NoveltyLevel
       variants: list[Variant]       # SNVs/indels relative to closest allele
       confidence_score: float       # 0–1 composite score
       functional_class: str         # F, ORF, P
       rss_annotation: RSSAnnotation
       supporting_reads: int
       coverage_at_variants: list[int]
       provisional_name: str         # e.g., "IGHV1-69*novel_01"
   ```

4. **Cross-sample consolidation:** If multiple samples carry the same novel allele, merge calls and increase confidence.

#### 5.4.4 HLA Typing

For assembled MHC contigs, perform HLA typing:

1. Extract assembled HLA gene regions (HLA-A, -B, -C, -DRB1, -DQB1, -DPB1, etc.) from the MHC assembly.
2. Align to IPD-IMGT/HLA database using minimap2.
3. Call alleles at field-level resolution (ideally 4-field from full-length assemblies).
4. For novel HLA alleles: same confidence scoring framework as Ig/TCR.

Since we have full assemblies (not short reads), we can achieve very high resolution. If assemblies span entire HLA genes, we can call alleles that existing tools (designed for short reads) cannot.

#### 5.4.5 KIR Haplotype Annotation

KIR loci have extensive structural variation (gene content varies between haplotypes):

1. Identify which KIR genes are present in each haplotype assembly.
2. Map to known KIR haplotype frameworks (A vs B haplotypes).
3. Call alleles for each present KIR gene against IPD-KIR database.
4. Report copy number of each gene per haplotype.

#### 5.4.6 Fc Receptor Annotation

- Liftoff-based gene model transfer for FCGR1A/B, FCGR2A/B/C, FCGR3A/B, FCAR, FCER1A/G
- CNV detection (especially FCGR3A/3B) via assembly graph analysis and read depth
- Allele calling against known functional variants (e.g., FCGR2A H131R, FCGR3A V158F)

---

### 5.5 Stage 5: Reporting & Metrics

#### 5.5.1 Coverage Metrics

Per-locus and per-sublocus coverage computed via mosdepth:

```
mosdepth --by loci.bed --thresholds 1,5,10,20,50 \
    prefix aligned.bam
```

Report:
- Mean/median depth per locus
- Fraction of locus covered at ≥Nx thresholds
- Coverage uniformity (coefficient of variation)
- Gaps in coverage (regions with <5x)

#### 5.5.2 Assembly Quality Metrics

Per-locus assembly statistics:

```python
@dataclass
class AssemblyMetrics:
    locus: str
    haplotype: int
    num_contigs: int
    total_length: int
    expected_length: int
    completeness: float          # total_length / expected_length
    n50: int
    largest_contig: int
    num_gaps: int                # In scaffolded assembly
    total_gap_length: int
    qv_estimate: float           # Estimated QV from Medaka
    misassembly_flags: int       # From reference alignment
```

#### 5.5.3 Summary Output

Generate a per-sample summary report:

```python
@dataclass
class SampleReport:
    sample_id: str
    barcode: str
    total_reads: int
    reads_passing_qc: int
    reads_per_locus: dict[str, int]
    assembly_metrics: dict[str, AssemblyMetrics]
    hla_types: dict[str, tuple[str, str]]  # Gene → (allele1, allele2)
    kir_haplotypes: tuple[list[str], list[str]]
    novel_alleles: list[NovelAlleleCall]
    ig_tcr_gene_table: pl.DataFrame  # Full gene segment annotation table
```

**Output formats:**

| Format | Contents | Use Case |
|---|---|---|
| `{sample}/report.html` | Interactive HTML with embedded Plotly charts | Human review |
| `{sample}/report.json` | Machine-readable full results | Downstream analysis |
| `{sample}/alleles.tsv` | AIRR-formatted gene segment table | Community standards |
| `{sample}/novel_alleles.tsv` | Novel allele calls with evidence | Allele submission |
| `{sample}/assembly/` | Per-locus FASTA + GFF3 | GenBank submission |
| `summary.tsv` | Cross-sample summary statistics | Batch overview |

---

## 6. CLI Design

```python
# cli.py
import click
from rich.console import Console

console = Console()

@click.group()
@click.version_option()
@click.option("--threads", "-t", default=8, help="Number of threads")
@click.option("--config", "-c", type=click.Path(), help="Pipeline config YAML")
@click.pass_context
def main(ctx, threads, config):
    """ImmunoPore: Nanopore immune locus analysis pipeline."""
    ctx.ensure_object(dict)
    ctx.obj["threads"] = threads
    ctx.obj["config"] = load_config(config)

@main.command()
@click.argument("input_path", type=click.Path(exists=True))
@click.option("--sample-sheet", "-s", type=click.Path(exists=True), required=True)
@click.option("--output", "-o", type=click.Path(), required=True)
@click.option("--reference", "-r", type=click.Path(exists=True), help="GRCh38 reference")
@click.pass_context
def run(ctx, input_path, sample_sheet, output, reference):
    """Run the full pipeline on basecalled reads."""
    ...

@main.command()
@click.argument("input_path", type=click.Path(exists=True))
@click.option("--output", "-o", type=click.Path(), required=True)
@click.pass_context
def qc(ctx, input_path, output):
    """Run QC and filtering only."""
    ...

@main.command()
@click.argument("aligned_bam", type=click.Path(exists=True))
@click.option("--locus", "-l", multiple=True, help="Specific loci to assemble")
@click.option("--output", "-o", type=click.Path(), required=True)
@click.pass_context
def assemble(ctx, aligned_bam, locus, output):
    """Assemble specific loci from aligned BAM."""
    ...

@main.command()
@click.argument("assembly_dir", type=click.Path(exists=True))
@click.option("--output", "-o", type=click.Path(), required=True)
@click.pass_context
def annotate(ctx, assembly_dir, output):
    """Annotate assembled contigs."""
    ...

@main.command()
@click.argument("assembly_dir", type=click.Path(exists=True))
@click.option("--imgt-db", type=click.Path(exists=True), help="Path to IMGT germline DB")
@click.option("--output", "-o", type=click.Path(), required=True)
@click.pass_context
def find_novel(ctx, assembly_dir, imgt_db, output):
    """Detect novel Ig/TCR alleles from assemblies."""
    ...

@main.command()
def check_tools():
    """Verify all external dependencies are installed."""
    ...

@main.command()
@click.option("--imgt/--no-imgt", default=True, help="Download IMGT germline databases")
@click.option("--hla/--no-hla", default=True, help="Download IPD-IMGT/HLA database")
@click.option("--kir/--no-kir", default=True, help="Download IPD-KIR database")
@click.option("--output", "-o", type=click.Path(), required=True)
def setup_databases(imgt, hla, kir, output):
    """Download and index reference databases."""
    ...
```

**Usage examples:**

```bash
# Full pipeline
immunopore run reads.bam -s samples.yaml -o results/ -r GRCh38.fa

# Just QC
immunopore qc reads.bam -o qc_results/

# Assemble specific loci
immunopore assemble aligned.bam -l IGH -l HLA -o assemblies/

# Novel allele detection on existing assemblies
immunopore find-novel assemblies/ --imgt-db imgt/ -o novel_alleles/

# Setup
immunopore check-tools
immunopore setup-databases -o databases/
```

---

## 7. Parallelization Strategy

The pipeline has natural parallelism at multiple levels:

```
Level 1: Per-sample               (embarrassingly parallel)
  Level 2: Per-locus              (independent after read extraction)
    Level 3: Per-haplotype        (independent after phasing)
      Level 4: Tool-internal      (minimap2 -t, flye --threads, etc.)
```

**Implementation:** Use `concurrent.futures.ProcessPoolExecutor` for Level 1–3 parallelism. Tool-internal threading is managed via the `--threads` flag passed to each subprocess. A global thread budget is managed to avoid oversubscription.

```python
# parallel.py
class ThreadBudget:
    """Manage thread allocation across concurrent tasks."""
    def __init__(self, total_threads: int):
        self._semaphore = threading.Semaphore(total_threads)
        self.total = total_threads

    @contextmanager
    def allocate(self, n: int) -> Generator[int, None, None]:
        """Reserve n threads for a task."""
        for _ in range(n):
            self._semaphore.acquire()
        try:
            yield n
        finally:
            for _ in range(n):
                self._semaphore.release()
```

---

## 8. Reference Database Management

The pipeline requires several reference databases. A `setup-databases` command handles download and indexing:

| Database | Source | Contents |
|---|---|---|
| GRCh38 + decoys | NCBI/EBI | Human reference genome |
| IMGT/GENE-DB | imgt.org | All known Ig/TCR germline V/D/J/C sequences |
| IPD-IMGT/HLA | ebi.ac.uk/ipd/imgt/hla | HLA allele sequences |
| IPD-KIR | ebi.ac.uk/ipd/kir | KIR allele sequences |
| GENCODE v44+ | gencodegenes.org | Gene annotations for liftover |

Databases are versioned and checksummed. The pipeline config stores paths and versions, and warns if databases are outdated.

---

## 9. Testing Strategy

| Level | Scope | Approach |
|---|---|---|
| Unit | Individual functions | pytest with synthetic inputs |
| Integration | Stage-level | Small simulated ONT datasets (badread or simulated from known genotypes) |
| End-to-end | Full pipeline | HG002 (Ashkenazi) ONT data + known HLA/Ig genotypes as truth set |
| Regression | Novel allele detection | Curated set of known novel alleles from published studies |

**Simulated test data:** Use [Badread](https://github.com/rrwick/Badread) to simulate ONT reads from known reference sequences with defined allele combinations. This allows testing novel allele detection with ground truth.

---

## 10. Limitations & Future Directions

### Current Limitations

- **Somatic vs germline:** Adaptive sampling captures genomic DNA. If B/T cells are a significant fraction of the input, some reads will carry somatically rearranged loci (V(D)J recombined). The pipeline currently focuses on germline assembly and treats rearranged reads as noise. A future module could specifically analyze the rearranged repertoire.
- **Structural variants:** While the pipeline detects gene-level CNV (presence/absence), complex SVs (nested duplications, inversions beyond known IGK configurations) may require manual curation.
- **Phasing completeness:** WhatsHap phasing depends on heterozygous variant density. Homozygous or low-diversity regions may not phase completely, leading to collapsed haplotypes.

### Future Extensions

- Somatic rearrangement analysis module (V(D)J junction characterization from the rearranged read fraction)
- Integration with T1K or other long-read HLA typers for cross-validation
- Structural variant calling using assembly graphs (Flye GFA output)
- Population-scale allele frequency database from multiple samples
- Automated IMGT allele submission formatting
- Snakemake/Nextflow workflow wrapper for HPC environments

---

## 11. Dependency Installation

```bash
# Core Python package
pip install immunopore

# External tools (conda recommended)
conda create -n immunopore -c bioconda -c conda-forge \
    minimap2>=2.28 \
    samtools>=1.20 \
    flye>=2.9.3 \
    medaka>=1.11 \
    igblast>=1.22 \
    mosdepth>=0.3.8 \
    whatshap>=2.1 \
    liftoff>=1.6

# Optional: HERRO (GPU error correction)
# See https://github.com/lbcb-sci/herro for installation

# Optional: Dorado (ONT basecaller/demuxer)
# See https://github.com/nanoporetech/dorado

# Verify installation
immunopore check-tools
```
