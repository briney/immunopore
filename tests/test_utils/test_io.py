"""Tests for I/O helpers."""

from __future__ import annotations

from pathlib import Path

from immunopore.utils.io import (
    compute_n50,
    compute_n90,
    mean_phred,
    parse_paf,
    read_fasta,
    read_fastq,
    write_fasta,
    write_fastq,
)


class TestFastqIO:
    def test_write_and_read_fastq(self, tmp_path: Path) -> None:
        records = [
            ("read1", "ACGTACGT", "IIIIIIII"),
            ("read2", "GGCCTTAA", "!!!!!!!!"),
        ]
        fq_path = tmp_path / "test.fastq"
        count = write_fastq(records, fq_path)
        assert count == 2

        read_back = list(read_fastq(fq_path))
        assert len(read_back) == 2
        assert read_back[0] == ("read1", "ACGTACGT", "IIIIIIII")
        assert read_back[1] == ("read2", "GGCCTTAA", "!!!!!!!!")

    def test_write_and_read_compressed(self, tmp_path: Path) -> None:
        records = [("r1", "ACGT", "IIII")]
        fq_path = tmp_path / "test.fastq.gz"
        count = write_fastq(records, fq_path, compress=True)
        assert count == 1

        read_back = list(read_fastq(fq_path))
        assert len(read_back) == 1
        assert read_back[0][1] == "ACGT"


class TestFastaIO:
    def test_write_and_read_fasta(self, tmp_path: Path) -> None:
        records = [
            ("contig1", "ACGTACGTACGT"),
            ("contig2", "GGCCTTAAGGCC"),
        ]
        fa_path = tmp_path / "test.fasta"
        count = write_fasta(records, fa_path, line_width=4)
        assert count == 2

        read_back = list(read_fasta(fa_path))
        assert len(read_back) == 2
        assert read_back[0] == ("contig1", "ACGTACGTACGT")
        assert read_back[1] == ("contig2", "GGCCTTAAGGCC")


class TestN50:
    def test_n50_basic(self) -> None:
        lengths = [100, 200, 300, 400, 500]
        assert compute_n50(lengths) == 400

    def test_n50_single(self) -> None:
        assert compute_n50([1000]) == 1000

    def test_n50_empty(self) -> None:
        assert compute_n50([]) == 0

    def test_n90_basic(self) -> None:
        lengths = [100, 200, 300, 400, 500]
        assert compute_n90(lengths) == 200

    def test_n90_empty(self) -> None:
        assert compute_n90([]) == 0


class TestParsePaf:
    def test_parse_paf(self, tmp_path: Path) -> None:
        paf_content = (
            "contig1\t10000\t0\t10000\t+\tchr14\t107043718\t105586437\t105596437\t9500\t10000\t60\n"
            "contig2\t5000\t0\t5000\t-\tchr14\t107043718\t106000000\t106005000\t4800\t5000\t55\n"
        )
        paf_path = tmp_path / "test.paf"
        paf_path.write_text(paf_content)

        df = parse_paf(paf_path)
        assert len(df) == 2
        assert df["query_name"][0] == "contig1"
        assert df["strand"][1] == "-"
        assert df["mapping_quality"][0] == 60

    def test_parse_empty_paf(self, tmp_path: Path) -> None:
        paf_path = tmp_path / "empty.paf"
        paf_path.write_text("")

        df = parse_paf(paf_path)
        assert len(df) == 0


class TestMeanPhred:
    def test_mean_phred(self) -> None:
        # 'I' = Phred 40, '!' = Phred 0
        assert mean_phred("IIII") == 40.0
        assert mean_phred("!!!!") == 0.0

    def test_mean_phred_empty(self) -> None:
        assert mean_phred("") == 0.0
