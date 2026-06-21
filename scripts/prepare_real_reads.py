#!/usr/bin/env python3
"""
prepare_real_reads.py — Download a subset of real Illumina reads from SRA/ENA.

Real reads are used ONLY for qualitative validation (mapping rate, compatibility).
They do NOT have known ground truth, so precision/recall/F1 are NOT computed.

Usage
-----
    # Show information and manual instructions (no download):
    python scripts/prepare_real_reads.py --run SRR826444

    # Download ~1000 reads using ENA:
    python scripts/prepare_real_reads.py --run SRR826444 --download --max-reads 1000

    # Specify output path:
    python scripts/prepare_real_reads.py --run SRR826444 --download \\
        --max-reads 1000 --output data/real/SRR826444_subset.fastq

Notes
-----
- Download requires internet access.
- The full SRR826444 dataset is ~15 M reads. This script downloads only a
  small subset (--max-reads) using ENA FastQ files.
- If download fails, manual instructions are printed.
"""

import argparse
import sys
import urllib.error
import urllib.request
import gzip
import io
from pathlib import Path

# ---------------------------------------------------------------------------
# Metadata for known runs
# ---------------------------------------------------------------------------

_KNOWN_RUNS: dict[str, dict] = {
    "SRR826444": {
        "organism": "Escherichia coli K-12",
        "platform": "Illumina HiSeq 2000",
        "read_length": "100 bp (paired-end)",
        "total_reads": "~15 M pairs",
        "source": "NCBI SRA / ENA",
        "ena_url": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826444/SRR826444_1.fastq.gz",
    },
}

_DEFAULT_OUTPUT_TPL = "data/real/{run}_subset.fastq"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _print_info(run: str) -> None:
    meta = _KNOWN_RUNS.get(run, {})
    print(f"[real-reads] Run: {run}")
    if meta:
        for k, v in meta.items():
            if k != "ena_url":
                print(f"[real-reads]   {k}: {v}")
    else:
        print(f"[real-reads]   (no metadata available for {run})")


def _print_manual_instructions(run: str, output: Path) -> None:
    meta = _KNOWN_RUNS.get(run, {})
    print()
    print("=" * 70)
    print("MANUAL DOWNLOAD INSTRUCTIONS")
    print("=" * 70)
    print(f"Run: {run}")
    print(f"Target: {output}")
    print()
    print("Option A — fastq-dump (SRA Toolkit):")
    print(f"  fastq-dump --split-files -X 1000 {run}")
    print(f"  mv {run}_1.fastq {output}")
    print()
    if meta.get("ena_url"):
        print("Option B — curl from ENA:")
        print(f'  curl -o {run}.fastq.gz "{meta["ena_url"]}"')
        print(f"  gunzip {run}.fastq.gz")
        print(f"  head -n 4000 {run}.fastq > {output}  # first 1000 reads")
    print("=" * 70)


def _download_subset(run: str, output: Path, max_reads: int) -> bool:
    """Download up to max_reads reads from ENA. Returns True on success."""
    meta = _KNOWN_RUNS.get(run)
    if not meta or not meta.get("ena_url"):
        print(f"[real-reads] No ENA URL available for {run}")
        return False

    url = meta["ena_url"]
    print(f"[real-reads] Downloading from ENA: {url}")
    print(f"[real-reads] Will keep first {max_reads} reads ({max_reads * 4} lines)")

    output.parent.mkdir(parents=True, exist_ok=True)

    try:
        req = urllib.request.Request(url, headers={"User-Agent": "fmindex-mapper-academic/1.0"})
        reads_written = 0
        lines_target = max_reads * 4

        with urllib.request.urlopen(req, timeout=120) as response, \
             output.open("w") as out_fh:
            # ENA FastQ files are gzip-compressed
            buf = io.BytesIO()
            total = 0
            print("[real-reads] Streaming compressed data …", end="", flush=True)
            while reads_written < max_reads:
                chunk = response.read(64 * 1024)
                if not chunk:
                    break
                buf.write(chunk)
                total += len(chunk)
                print(f"\r[real-reads] Downloaded {total / 1e6:.2f} MB …",
                      end="", flush=True)
                # Try to decompress what we have so far
                try:
                    buf.seek(0)
                    with gzip.GzipFile(fileobj=buf) as gz:
                        text = gz.read().decode("utf-8", errors="replace")
                    lines = text.splitlines()
                    for i, line in enumerate(lines[:lines_target]):
                        out_fh.write(line + "\n")
                    reads_written = min(len(lines) // 4, max_reads)
                    buf = io.BytesIO()  # reset
                    if reads_written >= max_reads:
                        break
                except (OSError, EOFError):
                    # Incomplete gzip block — keep accumulating
                    buf.seek(0, 2)  # seek to end
                    continue

        print(f"\r[real-reads] Downloaded and extracted {reads_written} reads")
        return reads_written > 0

    except urllib.error.URLError as exc:
        print(f"\n[real-reads] Download failed: {exc}")
        return False
    except OSError as exc:
        print(f"\n[real-reads] Write error: {exc}")
        return False


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Prepare a subset of real Illumina reads for qualitative validation. "
            "By default, only shows metadata and instructions."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--run", default="SRR826444",
                   help="SRA run accession (e.g. SRR826444)")
    p.add_argument("--download", action="store_true",
                   help="Actually download the subset (requires internet)")
    p.add_argument("--max-reads", type=int, default=1000,
                   help="Maximum number of reads to download")
    p.add_argument("--output",
                   help="Output FASTQ path (default: data/real/{run}_subset.fastq)")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    run = args.run
    output = Path(args.output or _DEFAULT_OUTPUT_TPL.format(run=run))

    _print_info(run)
    print()

    if not args.download:
        print("[real-reads] INFO: dry run — use --download to actually fetch reads.")
        print("[real-reads] Note: real reads have NO ground truth.")
        print("[real-reads]       Use real_reads_smoke_test.py for mapping rate only.")
        print()
        _print_manual_instructions(run, output)
        sys.exit(0)

    print(f"[real-reads] Output: {output}")
    ok = _download_subset(run, output, args.max_reads)
    if not ok:
        _print_manual_instructions(run, output)
        sys.exit(1)

    lines = sum(1 for _ in output.open())
    reads = lines // 4
    print(f"[real-reads] Saved {reads} reads to {output}")
    print()
    print("[real-reads] Next step:")
    print(f"  python scripts/real_reads_smoke_test.py \\")
    print(f"    --reads {output} \\")
    print(f"    --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \\")
    print(f"    --output results/logs/real_reads_smoke_test.md")


if __name__ == "__main__":
    main()
