"""Unit tests for the skani wrapper's command construction.

``external/skani.py`` sat at 62%: the optional algorithm parameters and the
whole ``build_dist_command`` path were uncovered. skani is the default ANI
backend (``--backend auto`` prefers it over fastANI), so a wrong flag here
changes every ANI value the classifier depends on.

All tests mock the executable; skani is not required.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from metadarkmatter.external.base import ExternalTool
from metadarkmatter.external.skani import Skani


@pytest.fixture(autouse=True)
def _clear_caches():
    ExternalTool._executable_cache.clear()
    yield
    ExternalTool._executable_cache.clear()


@pytest.fixture()
def skani() -> Skani:
    Skani._executable_cache["skani"] = Path("/usr/bin/skani")
    return Skani()


def _flag_value(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


class TestSkaniTriangleParameters:
    """Optional algorithm parameters on the triangle subcommand."""

    def test_defaults_omit_optional_flags(self, skani: Skani):
        cmd = skani.build_command(
            genomes=[Path("a.fna"), Path("b.fna")], output=Path("ani.txt")
        )
        assert cmd[:2] == ["/usr/bin/skani", "triangle"]
        assert _flag_value(cmd, "-o") == "ani.txt"
        assert _flag_value(cmd, "-t") == "4"
        # full_matrix defaults to True; the rest must not appear uninvited.
        assert "--full-matrix" in cmd
        for flag in ("-c", "-m", "--min-af", "-s", "--no-learned-ani", "--sparse"):
            assert flag not in cmd

    def test_all_optional_parameters(self, skani: Skani):
        cmd = skani.build_command(
            genomes=[Path("a.fna")],
            output=Path("ani.txt"),
            threads=16,
            compression_factor=30,
            marker_compression_factor=500,
            min_af=5.0,
            screen_threshold=50.0,
            full_matrix=False,
            sparse=True,
            no_learned_ani=True,
        )
        assert _flag_value(cmd, "-t") == "16"
        assert _flag_value(cmd, "-c") == "30"
        assert _flag_value(cmd, "-m") == "500"
        assert _flag_value(cmd, "--min-af") == "5.0"
        assert _flag_value(cmd, "-s") == "50.0"
        assert "--no-learned-ani" in cmd
        assert "--sparse" in cmd
        assert "--full-matrix" not in cmd

    @pytest.mark.parametrize("mode", ["medium", "slow"])
    def test_sensitivity_mode_flag(self, skani: Skani, mode: str):
        cmd = skani.build_command(
            genomes=[Path("a.fna")], output=Path("ani.txt"), mode=mode
        )
        assert f"--{mode}" in cmd

    @pytest.mark.parametrize("mode", [None, "default"])
    def test_default_mode_adds_no_flag(self, skani: Skani, mode: str | None):
        cmd = skani.build_command(
            genomes=[Path("a.fna")], output=Path("ani.txt"), mode=mode
        )
        assert not any(c.startswith("--medium") or c.startswith("--slow") for c in cmd)

    def test_compression_factor_wins_over_mode(self, skani: Skani):
        """skani rejects -c together with --medium/--slow, so only -c is sent."""
        cmd = skani.build_command(
            genomes=[Path("a.fna")],
            output=Path("ani.txt"),
            mode="slow",
            compression_factor=30,
        )
        assert _flag_value(cmd, "-c") == "30"
        assert "--slow" not in cmd

    def test_unknown_mode_raises(self, skani: Skani):
        with pytest.raises(ValueError, match="Unknown skani mode"):
            skani.build_command(
                genomes=[Path("a.fna")], output=Path("ani.txt"), mode="turbo"
            )


class TestSkaniTriangleGenomeInput:
    """Directory inputs are expanded; large sets go through a list file."""

    def test_directory_is_expanded_to_sorted_files(self, skani: Skani, tmp_path: Path):
        for name in ("b.fna", "a.fna", "c.fasta", "notes.txt"):
            (tmp_path / name).write_text(">x\nACGT\n")
        cmd = skani.build_command(genomes=tmp_path, output=tmp_path / "ani.txt")

        genome_args = [c for c in cmd if c.endswith((".fna", ".fasta"))]
        assert [Path(c).name for c in genome_args] == ["a.fna", "b.fna", "c.fasta"]
        # Non-FASTA files must not be passed to skani.
        assert not any(c.endswith(".txt") for c in genome_args)

    def test_large_directory_uses_list_file(self, skani: Skani, tmp_path: Path, monkeypatch):
        monkeypatch.setattr(Skani, "MAX_ARGV_GENOMES", 3)
        for i in range(5):
            (tmp_path / f"g{i}.fna").write_text(">x\nACGT\n")
        output = tmp_path / "out" / "ani.txt"

        cmd = skani.build_command(genomes=tmp_path, output=output)

        list_path = Path(_flag_value(cmd, "-l"))
        assert list_path.is_file()
        listed = list_path.read_text().splitlines()
        assert len(listed) == 5
        assert all(Path(line).is_file() for line in listed)
        # The genome paths themselves must not also be on the command line.
        assert not any(c.endswith(".fna") for c in cmd)


class TestSkaniDistCommand:
    """build_dist_command (query vs reference)."""

    def test_single_query_and_reference(self, skani: Skani):
        cmd = skani.build_dist_command(
            query=Path("q.fna"), reference=Path("ref.fna"), output=Path("dist.txt")
        )
        assert cmd[:2] == ["/usr/bin/skani", "dist"]
        assert _flag_value(cmd, "-q") == "q.fna"
        assert _flag_value(cmd, "-r") == "ref.fna"
        assert _flag_value(cmd, "-o") == "dist.txt"
        assert _flag_value(cmd, "-t") == "4"

    def test_multiple_queries_and_references_repeat_the_flag(self, skani: Skani):
        cmd = skani.build_dist_command(
            query=[Path("q1.fna"), Path("q2.fna")],
            reference=[Path("r1.fna"), Path("r2.fna"), Path("r3.fna")],
            output=Path("dist.txt"),
            threads=8,
        )
        assert cmd.count("-q") == 2
        assert cmd.count("-r") == 3
        assert _flag_value(cmd, "-t") == "8"
        # Each path must follow its own flag, not be concatenated.
        for i, name in ((cmd.index("-q"), "q1.fna"),):
            assert cmd[i + 1] == name
