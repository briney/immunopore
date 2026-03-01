# Novel Allele Detection

## Overview

ImmunoPore detects novel Ig/TCR alleles by comparing assembled gene segments to the IMGT reference database. Each candidate is classified, validated with a confidence score, and assigned a provisional name.

## Novelty Classification

| Level | Criteria |
|---|---|
| **KNOWN** | Exact match to an IMGT allele (100% identity) |
| **NOVEL_ALLELE** | New allele of a known gene (>=95% identity, >=1 SNV/indel) |
| **NOVEL_GENE** | New gene with no close match (>=80% identity) |
| **STRUCTURAL_VARIANT** | CNV, deletion, or insertion of gene segments (<80% identity) |

## Confidence Scoring

Each novel allele call receives a composite confidence score (0-1):

| Component | Weight | Description |
|---|---|---|
| Assembly quality | 0.30 | Local QV, no ambiguous bases |
| Read support | 0.30 | Number of reads spanning variant positions |
| Haplotype consistency | 0.20 | Variant on one or both haplotypes |
| RSS integrity | 0.10 | RSS presence and PWM score |
| Coding frame | 0.10 | ORF integrity |

Calls with confidence < 0.7 (configurable) are flagged as low-confidence.

## Provisional Naming

Novel alleles are named following the pattern:

```
{gene}*novel_{n:02d}
```

Examples:
- `IGHV1-69*novel_01`
- `IGHV3-30*novel_02`

Names are collision-free within a run. Cross-sample consolidation merges identical calls and boosts confidence.

## Cross-Sample Consolidation

When the same novel allele is found in multiple samples:
- Calls are merged based on matching gene + variant signature
- Confidence is boosted (+0.1 per additional sample, capped at +0.2)
- Supporting read counts are summed
