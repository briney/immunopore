"""Per-sample summary report generation."""

from __future__ import annotations

from pathlib import Path

import plotly.graph_objects as go

from immunopore.models import (
    AssemblyMetrics,
    GeneSegmentAnnotation,
    HLATypingResult,
    KIRHaplotypeResult,
    NovelAlleleCall,
    SampleReport,
)


def build_sample_report(
    sample_id: str,
    *,
    barcode: str | None = None,
    total_reads: int = 0,
    reads_passing_qc: int = 0,
    reads_per_locus: dict[str, int] | None = None,
    assembly_metrics: dict[str, AssemblyMetrics] | None = None,
    hla_types: dict[str, HLATypingResult] | None = None,
    kir_haplotypes: list[KIRHaplotypeResult] | None = None,
    novel_alleles: list[NovelAlleleCall] | None = None,
    gene_segments: list[GeneSegmentAnnotation] | None = None,
) -> SampleReport:
    """Aggregate all results into a SampleReport."""
    return SampleReport(
        sample_id=sample_id,
        barcode=barcode,
        total_reads=total_reads,
        reads_passing_qc=reads_passing_qc,
        reads_per_locus=reads_per_locus or {},
        assembly_metrics=assembly_metrics or {},
        hla_types=hla_types or {},
        kir_haplotypes=kir_haplotypes or [],
        novel_alleles=novel_alleles or [],
        gene_segments=gene_segments or [],
    )


def generate_html_report(
    report: SampleReport,
    output_path: Path,
) -> Path:
    """Generate an interactive HTML report for a sample.

    Args:
        report: SampleReport with all results.
        output_path: Path to write HTML file.

    Returns:
        Path to the generated HTML file.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)

    sections: list[str] = []

    # Header
    sections.append(f"<h1>ImmunoPore Report: {report.sample_id}</h1>")
    sections.append(f"<p>Barcode: {report.barcode or 'N/A'}</p>")

    # Summary stats
    sections.append("<h2>Summary Statistics</h2>")
    sections.append("<table border='1' cellpadding='5'>")
    sections.append(f"<tr><td>Total reads</td><td>{report.total_reads:,}</td></tr>")
    sections.append(f"<tr><td>Reads passing QC</td><td>{report.reads_passing_qc:,}</td></tr>")
    sections.append("</table>")

    # Reads per locus
    if report.reads_per_locus:
        sections.append("<h2>Reads per Locus</h2>")
        fig = go.Figure(
            data=[
                go.Bar(
                    x=list(report.reads_per_locus.keys()),
                    y=list(report.reads_per_locus.values()),
                )
            ]
        )
        fig.update_layout(title="Reads per Locus", xaxis_title="Locus", yaxis_title="Read Count")
        sections.append(fig.to_html(full_html=False, include_plotlyjs="cdn"))

    # Assembly metrics
    if report.assembly_metrics:
        sections.append("<h2>Assembly Metrics</h2>")
        sections.append("<table border='1' cellpadding='5'>")
        sections.append(
            "<tr><th>Locus</th><th>Contigs</th><th>Total Length</th>"
            "<th>N50</th><th>Completeness</th><th>QV</th></tr>"
        )
        for locus, metrics in report.assembly_metrics.items():
            sections.append(
                f"<tr><td>{locus}</td><td>{metrics.num_contigs}</td>"
                f"<td>{metrics.total_length:,}</td><td>{metrics.n50:,}</td>"
                f"<td>{metrics.completeness:.1%}</td><td>{metrics.qv_estimate:.1f}</td></tr>"
            )
        sections.append("</table>")

    # HLA types
    if report.hla_types:
        sections.append("<h2>HLA Typing</h2>")
        sections.append("<table border='1' cellpadding='5'>")
        sections.append(
            "<tr><th>Gene</th><th>Allele 1</th><th>Allele 2</th><th>Confidence</th></tr>"
        )
        for gene, result in report.hla_types.items():
            sections.append(
                f"<tr><td>{gene}</td><td>{result.allele1}</td>"
                f"<td>{result.allele2 or '-'}</td><td>{result.confidence:.2f}</td></tr>"
            )
        sections.append("</table>")

    # Novel alleles
    if report.novel_alleles:
        sections.append("<h2>Novel Alleles</h2>")
        sections.append("<table border='1' cellpadding='5'>")
        sections.append(
            "<tr><th>Gene</th><th>Novelty</th><th>Closest Allele</th>"
            "<th>Variants</th><th>Confidence</th><th>Name</th></tr>"
        )
        for call in report.novel_alleles:
            variant_str = "; ".join(f"{v.position}{v.ref}>{v.alt}" for v in call.variants)
            sections.append(
                f"<tr><td>{call.gene}</td><td>{call.novelty_level.value}</td>"
                f"<td>{call.closest_imgt_allele}</td><td>{variant_str}</td>"
                f"<td>{call.confidence_score:.2f}</td><td>{call.provisional_name}</td></tr>"
            )
        sections.append("</table>")

    # Gene segments
    if report.gene_segments:
        sections.append("<h2>Gene Segments</h2>")
        sections.append("<table border='1' cellpadding='5'>")
        sections.append(
            "<tr><th>Gene</th><th>Allele</th><th>Type</th><th>Class</th><th>Identity</th></tr>"
        )
        for seg in report.gene_segments:
            sections.append(
                f"<tr><td>{seg.gene}</td><td>{seg.allele}</td>"
                f"<td>{seg.segment_type}</td><td>{seg.functional_class}</td>"
                f"<td>{seg.identity_to_imgt:.1f}%</td></tr>"
            )
        sections.append("</table>")

    html = f"""<!DOCTYPE html>
<html>
<head><title>ImmunoPore Report: {report.sample_id}</title>
<style>
body {{ font-family: Arial, sans-serif; margin: 40px; }}
table {{ border-collapse: collapse; margin: 10px 0; }}
th {{ background-color: #f0f0f0; }}
</style>
</head>
<body>
{"".join(sections)}
</body>
</html>"""

    output_path.write_text(html)
    return output_path


def generate_cross_sample_summary(
    reports: list[SampleReport],
    output_path: Path,
) -> Path:
    """Generate a cross-sample summary TSV.

    Args:
        reports: List of SampleReports.
        output_path: Path to write summary.tsv.

    Returns:
        Path to the output file.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)

    lines = ["sample_id\tbarcode\ttotal_reads\treads_passing_qc\tnovel_alleles\n"]
    for report in reports:
        novel_count = len([a for a in report.novel_alleles if a.novelty_level.value != "known"])
        lines.append(
            f"{report.sample_id}\t{report.barcode or ''}\t{report.total_reads}\t"
            f"{report.reads_passing_qc}\t{novel_count}\n"
        )

    output_path.write_text("".join(lines))
    return output_path
