# Configuration Reference

ImmunoPore uses YAML configuration files. Default parameters are in `configs/default.yaml`.

## Usage

```bash
# Use defaults
immunopore run reads.bam -s samples.yaml -o results/ -r GRCh38.fa

# Override with custom config
immunopore -c custom.yaml run reads.bam -s samples.yaml -o results/ -r GRCh38.fa
```

## Parameters

### QC

| Parameter | Default | Description |
|---|---|---|
| `qc.min_read_length` | 1000 | Minimum read length (bp) |
| `qc.max_read_length` | 200000 | Maximum read length (bp) |
| `qc.min_quality` | 10 | Minimum mean Phred quality |
| `qc.min_quality_sup` | 20 | Minimum quality for SUP basecalls |

### Error Correction

| Parameter | Default | Description |
|---|---|---|
| `error_correction.mode` | auto | Method: auto, herro, canu, skip |
| `error_correction.herro_model` | null | HERRO model path |
| `error_correction.canu_genome_size` | 10m | Canu genome size estimate |

### Alignment

| Parameter | Default | Description |
|---|---|---|
| `alignment.minimap2_preset` | map-ont | minimap2 preset |
| `alignment.flank_size` | 50000 | Flank padding for locus extraction (bp) |

### Assembly

| Parameter | Default | Description |
|---|---|---|
| `assembly.assembler` | flye | Assembler: flye or hifiasm |
| `assembly.flye_read_type` | nano-hq | Flye read type flag |
| `assembly.min_overlap` | 3000 | Minimum overlap length |
| `assembly.medaka_model` | r1041_e82_400bps_sup_v5.0.0 | Medaka polishing model |

### Novel Allele Detection

| Parameter | Default | Description |
|---|---|---|
| `novel_alleles.min_confidence` | 0.7 | Minimum confidence score |
| `novel_alleles.min_read_support` | 10 | Minimum supporting reads |
| `novel_alleles.min_identity_known` | 1.0 | Identity threshold for KNOWN |
| `novel_alleles.min_identity_novel_allele` | 0.95 | Min identity for NOVEL_ALLELE |

## Sample Sheet Format

### YAML

```yaml
samples:
  - name: "donor_001"
    barcode: "barcode01"
    metadata:
      tissue: "PBMC"
      ethnicity: "EUR"
```

### CSV

```csv
name,barcode,tissue,ethnicity
donor_001,barcode01,PBMC,EUR
donor_002,barcode02,PBMC,AFR
```
