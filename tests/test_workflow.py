"""Run Snakemake on a copy of the test data, skipped if it isn't installed.

These tests use no conda environments and no wrappers: the dry runs stop at
trimming and merge_lanes only uses cat.
"""

import gzip
import shutil
import subprocess
from collections.abc import Callable
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
SNAKEMAKE = shutil.which("snakemake")

pytestmark = pytest.mark.skipif(SNAKEMAKE is None, reason="snakemake is not installed")


@pytest.fixture
def workdir(tmp_path: Path) -> Path:
    """Return a working directory with a copy of the test config and data."""
    for folder in ("config", "data"):
        shutil.copytree(REPO / ".test" / folder, tmp_path / folder)
    return tmp_path


def run_snakemake(workdir: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [
            SNAKEMAKE,
            "--snakefile",
            str(REPO / "workflow" / "Snakefile"),
            "--directory",
            str(workdir),
            "--cores",
            "1",
            *args,
        ],
        check=False,
        capture_output=True,
        text=True,
    )


def edit_sheet(workdir: Path, edit: Callable[[str], str]) -> None:
    sheet = workdir / "config" / "samples.tsv"
    sheet.write_text(edit(sheet.read_text()))


def read_names(path: Path) -> list[str]:
    """Return the read names of a FASTQ file, without the /1 or /2 suffix."""
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    return [line[1:].rsplit("/", 1)[0] for line in lines[::4]]


def drop_pool(sheet: str, pool: str) -> str:
    lines = sheet.splitlines(keepends=True)
    return "".join(line for line in lines if not line.startswith(f"{pool}\t"))


def drop_column(sheet: str, column: int) -> str:
    rows = [line.split("\t") for line in sheet.splitlines()]
    return "\n".join("\t".join(r[:column] + r[column + 1 :]) for r in rows) + "\n"


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        pytest.param(
            lambda s: drop_pool(s, "female"),
            "no rows for pool: female",
            id="missing_pool",
        ),
        pytest.param(
            lambda s: s.replace("male\tL2", "male\tL1"),
            "lane listed more than once: male L1",
            id="duplicate_lane",
        ),
        pytest.param(
            lambda s: s.replace("male_L2_R1", "male_L1_R1"),
            "FASTQ file listed more than once: data/male_L1_R1.fastq.gz",
            id="repeated_fastq",
        ),
        pytest.param(
            lambda s: s.replace("male_L2_R1.fastq.gz", "male_L2_R1.fastq"),
            "does not match",
            id="uncompressed_fastq",
        ),
        pytest.param(
            lambda s: s.replace("male\tL2", "male\tL_2"),
            "does not match",
            id="invalid_lane_name",
        ),
        pytest.param(
            lambda s: drop_column(s, 1),
            "'lane' is a required property",
            id="no_lane_column",
        ),
    ],
)
def test_invalid_sample_sheet_stops_the_workflow(workdir, edit, message):
    edit_sheet(workdir, edit)
    result = run_snakemake(workdir, "-n")
    assert result.returncode != 0
    assert message in result.stdout + result.stderr


@pytest.mark.parametrize(
    ("line", "message"),
    [
        pytest.param("", "'sample_name' is a required property", id="missing"),
        pytest.param('sample_name: "a/b"', "does not match", id="slash"),
        pytest.param('sample_name: ".."', "does not match", id="parent_folder"),
        pytest.param('sample_name: ""', "does not match", id="empty"),
    ],
)
def test_invalid_sample_name_stops_the_workflow(workdir, line, message):
    config = workdir / "config" / "config.yaml"
    config.write_text(config.read_text().replace('sample_name: "test"', line))
    result = run_snakemake(workdir, "-n")
    assert result.returncode != 0
    assert message in result.stdout + result.stderr


def test_hap2_fasta_column_is_optional(workdir):
    edit_sheet(workdir, lambda s: drop_column(s, 5))
    result = run_snakemake(workdir, "-n", "--forceall")
    assert result.returncode == 0, result.stderr
    assert "hap1" in result.stdout
    assert "hap2" not in result.stdout.replace(str(workdir), "")


def test_empty_hap2_fasta_analyses_hap1_only(workdir):
    edit_sheet(workdir, lambda s: s.replace("\tdata/hap2.fa", "\t"))
    result = run_snakemake(workdir, "-n", "--forceall")
    assert result.returncode == 0, result.stderr
    assert "hap1" in result.stdout
    assert "hap2" not in result.stdout.replace(str(workdir), "")


def test_hap2_fasta_filled_in_only_some_rows_stops_the_workflow(workdir):
    edit_sheet(workdir, lambda s: s.replace("data/hap2.fa", "", 1))
    result = run_snakemake(workdir, "-n")
    assert result.returncode != 0
    assert "all rows must use the same hap2_fasta" in result.stdout + result.stderr


def test_only_pools_with_several_lanes_are_merged(workdir):
    male = run_snakemake(workdir, "-n", "results/test/trimmomatic/male.trimmomatic.txt")
    female = run_snakemake(workdir, "-n", "results/test/trimmomatic/female.trimmomatic.txt")
    assert male.returncode == 0, male.stderr
    assert female.returncode == 0, female.stderr
    assert "merge_lanes" in male.stdout
    assert "merge_lanes" not in female.stdout


def test_merge_lanes_keeps_all_read_pairs_in_order(workdir):
    targets = [f"results/test/merged_fastq/male_{read}.fastq.gz" for read in ("R1", "R2")]
    result = run_snakemake(workdir, "--notemp", *targets)
    assert result.returncode == 0, result.stderr

    r1, r2 = (read_names(workdir / target) for target in targets)
    assert r1 == r2
    assert len(r1) == 2000
    assert len(set(r1)) == 2000
    assert r1[0].startswith("male_L1_")
    assert r1[-1].startswith("male_L2_")


def test_merge_lanes_writes_a_log_and_a_benchmark(workdir):
    result = run_snakemake(workdir, "--notemp", "results/test/merged_fastq/male_R1.fastq.gz")
    assert result.returncode == 0, result.stderr
    outdir = workdir / "results" / "test"
    assert (outdir / "logs" / "merge_lanes" / "male_R1.log").exists()
    header = (outdir / "benchmarks" / "merge_lanes" / "male_R1.tsv").read_text()
    assert header.startswith("s\t")
