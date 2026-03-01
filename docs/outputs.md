# Output Files

## Per-Sample Output Structure

```
{sample_id}/
    report.html           # Interactive HTML report
    report.json           # Machine-readable full results
    alleles.tsv           # AIRR-formatted gene segment table
    novel_alleles.tsv     # Novel allele calls with evidence
    assembly/
        {locus}.fasta     # Per-locus assembly
        {locus}.gff3      # Per-locus annotation
```

## File Descriptions

### report.html

Interactive HTML report with embedded Plotly charts:
- Sample overview and QC summary
- Coverage plots per locus
- Assembly metrics table
- Gene segment annotation table
- HLA typing results
- KIR haplotype diagram
- Novel allele calls

### report.json

Complete `SampleReport` serialized as JSON. Contains all fields from the HTML report in machine-readable format.

### alleles.tsv

AIRR Schema v1.4 compliant tab-separated table of annotated gene segments.

| Column | Description |
|---|---|
| gene_label | Gene name (e.g., IGHV1-69) |
| allele_label | Allele name (e.g., IGHV1-69*01) |
| segment_type | V, D, J, or C |
| functional_class | F (functional), ORF, or P (pseudogene) |
| start | Start position on assembly |
| end | End position on assembly |
| strand | + or - |
| identity | Percent identity to IMGT reference |

### novel_alleles.tsv

Novel allele calls with supporting evidence.

| Column | Description |
|---|---|
| gene | Gene name |
| closest_imgt_allele | Best-matching IMGT allele |
| novelty_level | known, novel_allele, novel_gene, structural_variant |
| variants | Semicolon-separated list of variants |
| confidence_score | Composite confidence (0-1) |
| functional_class | F, ORF, or P |
| supporting_reads | Number of reads supporting the call |
| provisional_name | Provisional allele name |

### summary.tsv

Cross-sample summary with one row per sample.
