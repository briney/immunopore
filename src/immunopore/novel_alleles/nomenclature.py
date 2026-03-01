"""Provisional naming for novel alleles following IMGT conventions."""

from __future__ import annotations


def assign_provisional_name(
    gene: str,
    existing_names: set[str] | None = None,
) -> str:
    """Assign a provisional name to a novel allele.

    Format: {gene}*novel_{n:02d}

    Args:
        gene: Gene name (e.g., "IGHV1-69").
        existing_names: Set of already-used names to avoid collisions.

    Returns:
        Provisional allele name (e.g., "IGHV1-69*novel_01").
    """
    used = existing_names or set()
    n = 1
    while True:
        name = f"{gene}*novel_{n:02d}"
        if name not in used:
            return name
        n += 1
