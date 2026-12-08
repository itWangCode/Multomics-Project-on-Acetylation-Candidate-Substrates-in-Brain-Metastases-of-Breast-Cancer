"""Download only the three independent HUMAN breast-BrM cases from GSE186344.

All downloads are atomic, resumable through curl, gzip-checked and SHA256 recorded.
The human biological replicate and the two mouse experiments are excluded.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv
import gzip
import hashlib
import json
import subprocess
import argparse
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
DEST = ROOT / "data/single_cell/bcbm/GSE186344"
SUFFIXES = ["Cell_Types_Annotations.csv.gz", "barcodes.tsv.gz", "features.tsv.gz",
            "matrix.mtx.gz"]
ALLOW_DOWNLOAD = False


def download(spec):
    accession, label, suffix = spec
    filename = f"{accession}_{label}_{suffix}"
    out = DEST / label / filename
    out.parent.mkdir(parents=True, exist_ok=True)
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5645nnn/{accession}/suppl/{filename}"
    if not out.exists():
        if not ALLOW_DOWNLOAD:
            raise FileNotFoundError(f"Missing {out}; rerun with --download")
        part = out.with_name(out.name + ".part")
        subprocess.run(["curl.exe" if __import__('os').name=='nt' else "curl", "-L", "--fail", "--retry", "4", "--retry-delay", "3",
                        "--connect-timeout", "30", "--max-time", "1200", "-C", "-",
                        "-o", str(part), url], check=True, capture_output=True)
        # Complete decompression tests the trailing CRC and uncompressed size.
        with gzip.open(part, "rb") as fh:
            while fh.read(4 * 1024 * 1024):
                pass
        part.replace(out)
    with gzip.open(out,"rb") as handle:
        while handle.read(4*1024*1024):pass
    sha = hashlib.sha256()
    with out.open("rb") as fh:
        while block := fh.read(4 * 1024 * 1024):
            sha.update(block)
    print(f"Verified {filename}: {out.stat().st_size} bytes", flush=True)
    return dict(accession=accession, patient=label, organism="Homo sapiens",
                tissue="Breast cancer brain metastasis", file=str(out.relative_to(ROOT)),
                bytes=out.stat().st_size, sha256=sha.hexdigest(), gzip_crc="PASS", url=url)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",default=None)
    parser.add_argument("--data",default=None)
    parser.add_argument("--download",action="store_true",help="Fetch missing files; default only verifies local data")
    args=parser.parse_args()
    ALLOW_DOWNLOAD=args.download
    if args.root:
        ROOT=Path(args.root).resolve()
    else:
        for candidate in [Path.cwd(),*Path(__file__).resolve().parents]:
            if (candidate/'data/references').exists():
                ROOT=candidate;break
            if (candidate/'BCMC/data/references').exists():
                ROOT=candidate/'BCMC';break
    DEST=Path(args.data) if args.data else ROOT/'data/single_cell/bcbm/GSE186344'
    specs = [(f"GSM564589{i}", f"Breast_{i}", suffix) for i in (1, 2, 3) for suffix in SUFFIXES]
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(download, specs))
    with (DEST / "download_manifest.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (DEST / "selection.json").write_text(json.dumps({
        "series": "GSE186344", "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186344",
        "independent_patients": 3, "excluded": ["other cancer primaries", "mouse models",
        "GSM5645908 Breast_1 biological replicate (avoid counting as independent patient)"],
        "raw_reads": "Human FASTQ not public according to submitter; processed UMI matrices are public"
    }, indent=2), encoding="utf-8")
