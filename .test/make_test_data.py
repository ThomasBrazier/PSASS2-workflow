"""Generate the small synthetic haplotypes and read pools in .test/data.

Run from any directory: python .test/make_test_data.py
"""

import gzip
import random
from pathlib import Path

DATA_DIR = Path(__file__).parent / "data"
# the short contigs around the long one are grouped by the test config
CONTIG_LENGTHS = (10_000, 30_000, 10_000)
GENOME_LENGTH = sum(CONTIG_LENGTHS)
SNP_SPACING = 200
READ_LENGTH = 150
INSERT_SIZE = 350
SHORT_INSERT_SIZE = 100
SHORT_INSERT_EVERY = 10
ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTGCTTG"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"
READ_PAIRS = 2_000
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def add_snps(rng: random.Random, sequence: str) -> str:
    """Return a copy of sequence with one SNP every SNP_SPACING bases."""
    bases = list(sequence)
    for position in range(SNP_SPACING // 2, len(bases), SNP_SPACING):
        bases[position] = rng.choice([b for b in "ACGT" if b != bases[position]])
    return "".join(bases)


def write_fasta(path: Path, name: str, sequence: str) -> None:
    """Write sequence cut into contigs of CONTIG_LENGTHS, named chr1, chr2, ..."""
    start = 0
    with path.open("w") as handle:
        for number, length in enumerate(CONTIG_LENGTHS, start=1):
            part = sequence[start : start + length]
            start += length
            lines = [part[i : i + 60] for i in range(0, len(part), 60)]
            handle.write(f">{name}_chr{number}\n" + "\n".join(lines) + "\n")


def write_reads(rng: random.Random, prefix: str, template: str, pairs: int) -> None:
    """Write a FASTQ pair of reads simulated without errors from template.

    Every SHORT_INSERT_EVERY pairs, the insert is shorter than the reads, so
    they read through into the adapters.
    """
    quality = "I" * READ_LENGTH
    records = {"R1": [], "R2": []}
    for pair in range(pairs):
        size = SHORT_INSERT_SIZE if pair % SHORT_INSERT_EVERY == 0 else INSERT_SIZE
        start = rng.randrange(len(template) - size)
        fragment = template[start : start + size]
        reverse = fragment.translate(COMPLEMENT)[::-1]
        read1 = (fragment + ADAPTER_R1)[:READ_LENGTH]
        read2 = (reverse + ADAPTER_R2)[:READ_LENGTH]
        name = f"{prefix}_{pair}"
        records["R1"].append(f"@{name}/1\n{read1}\n+\n{quality}\n")
        records["R2"].append(f"@{name}/2\n{read2}\n+\n{quality}\n")
    for read, lines in records.items():
        path = DATA_DIR / f"{prefix}_{read}.fastq.gz"
        # mtime=0 keeps the output identical between runs
        with (
            path.open("wb") as raw,
            gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle,
        ):
            handle.write("".join(lines).encode())


def main() -> None:
    rng = random.Random(42)
    DATA_DIR.mkdir(exist_ok=True)
    hap1 = "".join(rng.choices("ACGT", k=GENOME_LENGTH))
    hap2 = add_snps(rng, hap1)
    write_fasta(DATA_DIR / "hap1.fa", "hap1", hap1)
    write_fasta(DATA_DIR / "hap2.fa", "hap2", hap2)
    # male has two lanes and female one, to test pools with and without merging
    write_reads(rng, "male_L1", hap1, READ_PAIRS // 2)
    write_reads(rng, "male_L2", hap1, READ_PAIRS // 2)
    write_reads(rng, "female", hap2, READ_PAIRS)


if __name__ == "__main__":
    main()
