#!/usr/bin/env python3
"""
prepare_dataset.py — Download and validate reference genomes from NCBI.

Downloads any NCBI nucleotide sequence (default: Escherichia coli K-12 MG1655,
NC_000913.3) using the Entrez E-utilities public API. No external dependencies
required (uses urllib from the Python standard library).

Usage
-----
    # Download E. coli K-12 MG1655 (default):
    python scripts/prepare_dataset.py

    # Download PhiX174 (small reference, no truncation needed):
    python scripts/prepare_dataset.py --accession NC_001422.1 \\
        --output data/reference/phix174_NC_001422_1.fasta

    # Download lambda phage, truncate to 5 Kbp:
    python scripts/prepare_dataset.py --accession NC_001416.1 \\
        --output data/reference/lambda_NC_001416_1.fasta --max-length 5000

    # Provide your email (recommended by NCBI for production use):
    python scripts/prepare_dataset.py --email your@email.com

    # Truncate after download for demos:
    python scripts/prepare_dataset.py --max-length 50000

    # Dry run — show what would happen without downloading:
    python scripts/prepare_dataset.py --dry-run

Notes
-----
- NCBI E-utilities rate limit: 3 requests/s without API key, 10/s with one.
- For large sequences (> 1 Mbp) the download may take 10-30 seconds.
- If automatic download fails (no internet access), manual instructions are printed.
"""

import argparse
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
DEFAULT_ACCESSION = "NC_000913.3"
DEFAULT_OUTPUT = "data/reference/ecoli_k12_mg1655_NC_000913_3.fasta"
CHUNK_SIZE = 1 << 16  # 64 KiB
_WARN_LARGE = 2_000_000  # warn when genome > 2 Mbp (slow SA construction)


# ---------------------------------------------------------------------------
# NCBI download
# ---------------------------------------------------------------------------

def _build_url(accession: str, email: str) -> str:
    params = {
        "db":       "nuccore",
        "id":       accession,
        "rettype":  "fasta",
        "retmode":  "text",
        "tool":     "fmindex-mapper-academic",
        "email":    email,
    }
    return f"{NCBI_EFETCH_URL}?{urllib.parse.urlencode(params)}"


def download_fasta(accession: str, output_path: Path, email: str,
                   timeout: int = 60) -> bool:
    """Download a FASTA from NCBI E-utilities. Returns True on success."""
    url = _build_url(accession, email)
    print(f"[prepare_dataset] Fetching {accession} from NCBI E-utilities …")
    print(f"[prepare_dataset] URL: {url}")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "fmindex-mapper-academic/1.0"})
        output_path.parent.mkdir(parents=True, exist_ok=True)
        t0 = time.perf_counter()
        with urllib.request.urlopen(req, timeout=timeout) as response, \
                output_path.open("wb") as out_fh:
            total_bytes = 0
            while True:
                chunk = response.read(CHUNK_SIZE)
                if not chunk:
                    break
                out_fh.write(chunk)
                total_bytes += len(chunk)
                print(f"\r[prepare_dataset] Downloaded: {total_bytes / 1e6:.2f} MB …",
                      end="", flush=True)
        elapsed = time.perf_counter() - t0
        print(f"\r[prepare_dataset] Downloaded: {total_bytes / 1e6:.2f} MB in {elapsed:.1f} s")
        return True
    except urllib.error.URLError as exc:
        print(f"\n[prepare_dataset] Download failed: {exc}")
        return False
    except OSError as exc:
        print(f"\n[prepare_dataset] Write error: {exc}")
        return False


def _print_manual_instructions(accession: str, output_path: Path) -> None:
    print()
    print("=" * 70)
    print("MANUAL DOWNLOAD INSTRUCTIONS")
    print("=" * 70)
    print(f"Accession: {accession}")
    print(f"Target:    {output_path}")
    print()
    print("Option A — NCBI website:")
    print(f"  1. Go to: https://www.ncbi.nlm.nih.gov/nuccore/{accession}")
    print('  2. Click "Send to" → "File" → Format: FASTA → "Create File"')
    print(f"  3. Save as: {output_path}")
    print()
    print("Option B — curl (if available):")
    print(f'  curl -o "{output_path}" \\')
    print(f'    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
          f'?db=nuccore&id={accession}&rettype=fasta&retmode=text"')
    print()
    print("Option C — wget (if available):")
    print(f'  wget -O "{output_path}" \\')
    print(f'    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
          f'?db=nuccore&id={accession}&rettype=fasta&retmode=text"')
    print("=" * 70)


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def validate_fasta(path: Path) -> tuple[bool, str, int]:
    """Return (ok, contig_name, total_bp). Reads header + sequence."""
    try:
        with path.open("r") as fh:
            first_line = fh.readline().strip()
            if not first_line.startswith(">"):
                return False, "", 0
            contig_name = first_line[1:].split()[0]
            total_bp = sum(
                len(line.strip())
                for line in fh
                if line.strip() and not line.startswith(">")
            )
        return True, contig_name, total_bp
    except OSError:
        return False, "", 0


def _truncate_fasta(path: Path, max_length: int, contig_name: str) -> int:
    """Overwrite path with only the first max_length bp of sequence."""
    collected: list[str] = []
    remaining = max_length
    with path.open("r") as fh:
        next(fh)  # skip header
        for line in fh:
            if not line.strip() or line.startswith(">"):
                break
            seg = line.strip()[:remaining]
            collected.append(seg)
            remaining -= len(seg)
            if remaining <= 0:
                break
    actual = sum(len(s) for s in collected)
    with path.open("w") as fh:
        fh.write(f">{contig_name} [truncated to {actual} bp]\n")
        for seg in collected:
            fh.write(seg + "\n")
    return actual


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Download and validate the E. coli K-12 MG1655 reference genome.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--accession",  default=DEFAULT_ACCESSION,
                   help="NCBI accession number to download")
    p.add_argument("--output",     default=DEFAULT_OUTPUT,
                   help="Output FASTA path")
    p.add_argument("--email",      default="anonymous@example.com",
                   help="Email address for NCBI E-utilities (recommended)")
    p.add_argument("--max-length", type=int, default=None,
                   help="Truncate sequence to this many bp after download (demo mode)")
    p.add_argument("--timeout",    type=int, default=120,
                   help="HTTP timeout in seconds")
    p.add_argument("--dry-run",    action="store_true",
                   help="Show what would be done without downloading")
    p.add_argument("--force",      action="store_true",
                   help="Overwrite existing output file")
    return p.parse_args()


def main() -> None:
    args   = parse_args()
    out    = Path(args.output)

    print(f"[prepare_dataset] Accession: {args.accession}")
    print(f"[prepare_dataset] Output:  {out}")

    if args.dry_run:
        print("[prepare_dataset] DRY RUN — no files will be downloaded or written.")
        url = _build_url(args.accession, args.email)
        print(f"[prepare_dataset] Would fetch: {url}")
        print(f"[prepare_dataset] Would write to: {out.resolve()}")
        if args.max_length:
            print(f"[prepare_dataset] Would truncate to: {args.max_length:,} bp")
        sys.exit(0)

    # ---- Skip if already exists ----
    if out.exists() and not args.force:
        print(f"[prepare_dataset] File already exists: {out}")
        print("[prepare_dataset] Use --force to overwrite.")
    else:
        # ---- Try automatic download ----
        success = download_fasta(args.accession, out, args.email, args.timeout)
        if not success:
            _print_manual_instructions(args.accession, out)
            print("[prepare_dataset] Re-run after manually placing the file.")
            sys.exit(1)

    # ---- Validate ----
    ok, contig_name, total_bp = validate_fasta(out)
    if not ok:
        print(f"[prepare_dataset] ERROR: file does not look like a valid FASTA: {out}")
        sys.exit(1)

    # ---- Truncate if requested ----
    if args.max_length and total_bp > args.max_length:
        print(f"[prepare_dataset] Truncating {total_bp:,} bp → {args.max_length:,} bp …")
        total_bp = _truncate_fasta(out, args.max_length, contig_name)
        print(f"[prepare_dataset] Truncated file written to: {out}")

    if total_bp > _WARN_LARGE:
        print(f"[prepare_dataset] NOTE: {total_bp:,} bp > {_WARN_LARGE:,} bp.")
        print("[prepare_dataset] The academic O(n² log n) suffix array will be slow.")
        print("[prepare_dataset] Use --max-length with build_index.py for fast demos.")

    file_size_mb = out.stat().st_size / 1e6
    print()
    print("[prepare_dataset] Reference genome ready.")
    print(f"  Accession:   {args.accession}")
    print(f"  Contig:      {contig_name}")
    print(f"  Length:      {total_bp:,} bp")
    print(f"  File:        {out}")
    print(f"  Size:        {file_size_mb:.2f} MB")
    print()
    print("[prepare_dataset] Next steps:")
    print(f"  python scripts/simulate_reads.py --reference {out} "
          f"--max-length 5000 --num-reads 200 --read-length 100 "
          f"--output-fastq data/synthetic/reads.fastq "
          f"--output-truth data/synthetic/ground_truth.csv")
    print(f"  python scripts/build_index.py --reference {out} "
          f"--max-length 5000 --output results/index/fm_index.pkl")


if __name__ == "__main__":
    main()
