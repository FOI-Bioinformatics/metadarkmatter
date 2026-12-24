"""Unit tests for the Prodigal gene-prediction wrapper.

``external/prodigal.py`` was almost entirely uncovered (16%), so a wrong argv
or a mangled protein header would not have been caught by the suite. Prodigal
feeds ``mdm proteins predict``, whose output is consumed by AAI computation,
where header format decides which genome a protein is attributed to.

All tests mock the executable; Prodigal itself is not required.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from metadarkmatter.external.base import ExternalTool, ToolResult
from metadarkmatter.external.prodigal import Prodigal


@pytest.fixture(autouse=True)
def _clear_caches():
    ExternalTool._executable_cache.clear()
    yield
    ExternalTool._executable_cache.clear()


@pytest.fixture()
def prodigal() -> Prodigal:
    """Prodigal instance with a cached mock executable."""
    Prodigal._executable_cache["prodigal"] = Path("/usr/bin/prodigal")
    return Prodigal()


def _ok_result(cmd: tuple[str, ...] = ("prodigal",)) -> ToolResult:
    return ToolResult(
        command=cmd,
        return_code=0,
        stdout="",
        stderr="",
        elapsed_seconds=0.1,
    )


class TestProdigalBuildCommand:
    """build_command argv construction."""

    def test_minimal_command(self, prodigal: Prodigal):
        cmd = prodigal.build_command(
            input_file=Path("genome.fna"), output_proteins=Path("out.faa")
        )
        assert cmd[0] == "/usr/bin/prodigal"
        assert cmd[1:5] == ["-i", "genome.fna", "-a", "out.faa"]
        # Procedure is always stated explicitly rather than left to the default.
        assert cmd[cmd.index("-p") + 1] == "single"
        assert "-q" in cmd

    def test_requires_input_file(self, prodigal: Prodigal):
        with pytest.raises(ValueError, match="input_file"):
            prodigal.build_command(output_proteins=Path("out.faa"))

    def test_requires_output_proteins(self, prodigal: Prodigal):
        with pytest.raises(ValueError, match="output_proteins"):
            prodigal.build_command(input_file=Path("genome.fna"))

    def test_meta_procedure(self, prodigal: Prodigal):
        cmd = prodigal.build_command(
            input_file=Path("contigs.fna"),
            output_proteins=Path("out.faa"),
            procedure="meta",
        )
        assert cmd[cmd.index("-p") + 1] == "meta"

    def test_unknown_procedure_falls_back_to_single(self, prodigal: Prodigal):
        """An unrecognised procedure must not reach Prodigal verbatim."""
        cmd = prodigal.build_command(
            input_file=Path("g.fna"), output_proteins=Path("o.faa"), procedure="nonsense"
        )
        assert cmd[cmd.index("-p") + 1] == "single"

    def test_optional_gene_and_gff_outputs(self, prodigal: Prodigal):
        cmd = prodigal.build_command(
            input_file=Path("genome.fna"),
            output_proteins=Path("out.faa"),
            output_genes=Path("out.fna"),
            output_gff=Path("out.gff"),
        )
        assert cmd[cmd.index("-d") + 1] == "out.fna"
        # GFF output needs both the format flag and the destination.
        assert cmd[cmd.index("-f") + 1] == "gff"
        assert cmd[cmd.index("-o") + 1] == "out.gff"

    def test_quiet_disabled_and_closed_ends(self, prodigal: Prodigal):
        cmd = prodigal.build_command(
            input_file=Path("genome.fna"),
            output_proteins=Path("out.faa"),
            quiet=False,
            closed_ends=True,
        )
        assert "-q" not in cmd
        assert "-c" in cmd


class TestProdigalPredict:
    """predict() passes arguments through and prepares the output directory."""

    def test_creates_output_directory(self, prodigal: Prodigal, tmp_path: Path):
        out = tmp_path / "nested" / "dir" / "proteins.faa"
        with patch.object(Prodigal, "run", return_value=_ok_result()) as mock_run:
            prodigal.predict(input_file=tmp_path / "g.fna", output_proteins=out)
        assert out.parent.is_dir()
        assert mock_run.call_args.kwargs["output_proteins"] == out

    def test_passes_options_through(self, prodigal: Prodigal, tmp_path: Path):
        with patch.object(Prodigal, "run", return_value=_ok_result()) as mock_run:
            prodigal.predict(
                input_file=tmp_path / "g.fna",
                output_proteins=tmp_path / "o.faa",
                output_genes=tmp_path / "o.fna",
                output_gff=tmp_path / "o.gff",
                procedure="meta",
                quiet=False,
                closed_ends=True,
                timeout=42.0,
            )
        kwargs = mock_run.call_args.kwargs
        assert kwargs["procedure"] == "meta"
        assert kwargs["quiet"] is False
        assert kwargs["closed_ends"] is True
        assert kwargs["timeout"] == 42.0


class TestProdigalReformatHeaders:
    """Header rewriting; the AAI pipeline attributes proteins by this prefix."""

    def test_standard_prodigal_header(self, prodigal: Prodigal, tmp_path: Path):
        src = tmp_path / "raw.faa"
        src.write_text(
            ">contig_1 # 1 # 1374 # 1 # ID=1_1;partial=10;start_type=ATG\n"
            "MKV*\n"
            ">contig_1 # 1400 # 2000 # -1 # ID=1_2;partial=00;start_type=GTG\n"
            "MAA*\n"
        )
        dst = tmp_path / "out.faa"

        count = prodigal._reformat_headers(src, dst, "GCF_000123456.1")

        assert count == 2
        lines = dst.read_text().splitlines()
        assert lines[0] == ">GCF_000123456.1|contig_1_1_1"
        assert lines[2] == ">GCF_000123456.1|contig_1_1_2"
        # Sequence lines must pass through untouched.
        assert lines[1] == "MKV*"
        assert lines[3] == "MAA*"

    def test_header_without_id_field_falls_back_to_prefix(
        self, prodigal: Prodigal, tmp_path: Path
    ):
        """A header the pattern does not match is still prefixed, not dropped."""
        src = tmp_path / "raw.faa"
        src.write_text(">someprotein description here\nMKV*\n")
        dst = tmp_path / "out.faa"

        count = prodigal._reformat_headers(src, dst, "GCF_000123456.1")

        assert count == 1
        assert dst.read_text().splitlines()[0] == ">GCF_000123456.1|someprotein"

    def test_output_is_parsed_back_to_the_same_genome(
        self, prodigal: Prodigal, tmp_path: Path
    ):
        """Headers written here must round-trip through the AAI parser."""
        from metadarkmatter.core.aai_matrix_builder import (
            extract_genome_from_protein_header,
        )

        src = tmp_path / "raw.faa"
        src.write_text(">NZ_CP007557.1 # 1 # 1374 # 1 # ID=1_1;partial=10\nMKV*\n")
        dst = tmp_path / "out.faa"

        for accession in ("GCF_000123456.1", "GCA_000123456.1", "custom_strain_SCHUS4"):
            prodigal._reformat_headers(src, dst, accession)
            header = dst.read_text().splitlines()[0]
            assert extract_genome_from_protein_header(header) == accession

    def test_creates_output_directory(self, prodigal: Prodigal, tmp_path: Path):
        src = tmp_path / "raw.faa"
        src.write_text(">c1 # 1 # 9 # 1 # ID=1_1;\nM*\n")
        dst = tmp_path / "new" / "out.faa"

        prodigal._reformat_headers(src, dst, "GCF_000123456.1")

        assert dst.is_file()

    def test_empty_input(self, prodigal: Prodigal, tmp_path: Path):
        src = tmp_path / "raw.faa"
        src.write_text("")
        dst = tmp_path / "out.faa"

        assert prodigal._reformat_headers(src, dst, "GCF_000123456.1") == 0
        assert dst.read_text() == ""


class TestProdigalPredictWithPrefix:
    """predict_with_prefix runs Prodigal to a temp file, then rewrites headers."""

    def test_writes_prefixed_output_and_removes_temp_file(
        self, prodigal: Prodigal, tmp_path: Path
    ):
        captured: dict[str, Path] = {}

        def fake_run(**kwargs: object) -> ToolResult:
            tmp = Path(str(kwargs["output_proteins"]))
            captured["tmp"] = tmp
            tmp.write_text(">c1 # 1 # 99 # 1 # ID=1_1;partial=00\nMKV*\n")
            return _ok_result()

        out = tmp_path / "proteins.faa"
        with patch.object(Prodigal, "run", side_effect=fake_run):
            result = prodigal.predict_with_prefix(
                input_file=tmp_path / "g.fna",
                output_proteins=out,
                genome_accession="GCF_000123456.1",
            )

        assert result.success
        assert out.read_text().splitlines()[0] == ">GCF_000123456.1|c1_1_1"
        # The intermediate file must not be left behind.
        assert not captured["tmp"].exists()

    def test_failed_run_returns_result_without_writing_output(
        self, prodigal: Prodigal, tmp_path: Path
    ):
        failure = ToolResult(
            command=("prodigal",),
            return_code=1,
            stdout="",
            stderr="boom",
            elapsed_seconds=0.1,
        )
        out = tmp_path / "proteins.faa"

        with patch.object(Prodigal, "run", return_value=failure):
            result = prodigal.predict_with_prefix(
                input_file=tmp_path / "g.fna",
                output_proteins=out,
                genome_accession="GCF_000123456.1",
            )

        assert not result.success
        assert not out.exists()

    def test_temp_file_removed_when_run_raises(self, prodigal: Prodigal, tmp_path: Path):
        """An exception mid-run must not leak the temp file."""
        seen: dict[str, Path] = {}

        def exploding_run(**kwargs: object) -> ToolResult:
            seen["tmp"] = Path(str(kwargs["output_proteins"]))
            raise RuntimeError("prodigal died")

        with patch.object(Prodigal, "run", side_effect=exploding_run):
            with pytest.raises(RuntimeError, match="prodigal died"):
                prodigal.predict_with_prefix(
                    input_file=tmp_path / "g.fna",
                    output_proteins=tmp_path / "o.faa",
                    genome_accession="GCF_000123456.1",
                )

        assert not seen["tmp"].exists()
