"""Acquire public GEO BCBM arrays and preserve auditable sample metadata.

Run from any directory with Python >=3.10 and pandas installed. No credentials.
Download is opt-in; an offline run validates files and re-creates metadata.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import io
from pathlib import Path
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from collections import Counter, defaultdict

import pandas as pd

BASE = Path(__file__).resolve().parents[2]
ROOT = BASE / "data" / "bulk" / "bcbm"
REGISTRY = {
    "GSE125989": {
        "platform": "GPL571", "n": 32, "design": "patient_matched_primary_brain",
        "series_bucket": "GSE125nnn", "scale": "log2_MAS5_as_deposited",
        "role": "paired_discovery", "pmid": "31527824",
        "limitations": "16 patients; FFPE; treatment and subtype changes are potential confounders; not a survival cohort",
    },
    "GSE43837": {
        "platform": "GPL1352", "n": 38, "design": "independent_HER2_positive_case_control",
        "series_bucket": "GSE43nnn", "scale": "MAS5_linear_as_deposited_requires_log2",
        "role": "independent_direction_validation", "pmid": "24625110",
        "limitations": "19 HER2+ brain metastases versus 19 HER2+ nonmetastatic primaries; NOT patient-paired; platform/tissue/source confounding",
    },
    "GSE12276": {
        "platform": "GPL570", "n": 204, "design": "primary_tumors_selected_for_known_relapse",
        "series_bucket": "GSE12nnn", "scale": "MAS5_linear_as_deposited_requires_log2",
        "role": "brain_versus_other_relapse_exploratory", "pmid": "19421193",
        "limitations": "Outcome-selected cohort; brain vs other relapse; survival time field has no explicit censoring/status definition in matrix; do not construct OS or population brain-risk estimates",
    },
    "GSE2034": {
        "platform": "GPL96", "n": 286, "design": "primary_breast_distant_relapse_followup",
        "series_bucket": "GSE2nnn", "scale": "MAS5_linear_as_deposited_requires_log2",
        "role": "distant_relapse_survival_method_demonstration", "pmid": "15721472",
        "limitations": "Lymph-node-negative primary breast cancers; distant relapse-free survival NOT brain-metastasis survival; brain relapse flag has no separately validated time-to-brain event",
    },
}


def registry_files(root: Path = ROOT, include_family: bool = True, include_atlas: bool = True):
    for acc, spec in REGISTRY.items():
        name = f"{acc}_series_matrix.txt.gz"
        yield {"accession": acc, "kind": "series_matrix", "url":
               f"https://ftp.ncbi.nlm.nih.gov/geo/series/{spec['series_bucket']}/{acc}/matrix/{name}",
               "path": root / "raw" / acc / name}
    for gpl, bucket in [("GPL571", "GPLnnn"), ("GPL1352", "GPL1nnn"), ("GPL570", "GPLnnn"), ("GPL96", "GPLnnn")]:
        yield {"accession": gpl, "kind": "platform_annotation", "url":
               f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{bucket}/{gpl}/annot/{gpl}.annot.gz",
               "path": root / "raw" / "platforms" / f"{gpl}.annot.gz"}
    if include_family:
        yield {"accession": "GSE2034", "kind": "family_soft_clinical_source",
               "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2034/soft/GSE2034_family.soft.gz",
               "path": root / "raw" / "GSE2034" / "GSE2034_family.soft.gz"}
    if include_atlas:
        yield {"accession":"GSE322943","kind":"metadata_only_matrix","url":
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322943/matrix/GSE322943_series_matrix.txt.gz",
            "path":root/"raw/GSE322943/GSE322943_series_matrix.txt.gz"}
        yield {"accession":"GSE322943","kind":"bulk_counts_xlsx","url":
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322943/suppl/GSE322943_UKHD-NCH-Breast-Cancer-Brain-Metastases-discovery-cohort_counts.xlsx",
            "path":root/"raw/GSE322943/GSE322943_counts.xlsx"}


def verify_gzip(path: Path) -> dict:
    """Read the entire member(s), validating CRC/ISIZE and detecting truncation."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
    expanded = 0
    with gzip.open(path, "rb") as handle:
        while chunk := handle.read(1024 * 1024):
            expanded += len(chunk)
    if expanded == 0:
        raise ValueError(f"Empty gzip: {path}")
    return {"bytes": path.stat().st_size, "expanded_bytes": expanded,
            "sha256": digest.hexdigest(), "gzip_crc_verified": True}


def verify_container(path,item):
    if item["kind"]=="bulk_counts_xlsx":
        with zipfile.ZipFile(path) as archive:
            if archive.testzip() is not None:raise ValueError("Corrupt XLSX count archive")
        if path.stat().st_size!=20770039:raise ValueError("Unexpected official GEO XLSX size")
    else:verify_gzip(path)


def download(item: dict):
    path = item["path"]
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        try:
            verify_container(path,item)
            return
        except (OSError, EOFError, ValueError):
            # Preserve the old file until a complete replacement has passed validation.
            pass
    partial = path.with_name(path.name + ".part")
    command = ["curl.exe" if os.name == "nt" else "curl", "-L", "--fail",
               "--retry", "4", "--connect-timeout", "30", "--max-time", "900",
               item["url"], "-o", str(partial)]
    subprocess.run(command, check=True)
    verify_container(partial,item)
    partial.replace(path)


def read_series_header(path: Path):
    """Do not collapse repeated GEO keys (especially characteristics)."""
    rows, samples, series = [], defaultdict(list), defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for fields in csv.reader(handle, delimiter="\t"):
            if not fields:
                continue
            key = fields[0]
            if key == "!series_matrix_table_begin":
                break
            if key.startswith("!Sample_"):
                samples[key.removeprefix("!Sample_")].append(fields[1:])
            elif key.startswith("!Series_"):
                series[key.removeprefix("!Series_")].append(fields[1:])
    ids = samples["geo_accession"][0]
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicated GEO sample accessions")
    for key, occurrences in samples.items():
        for occurrence, values in enumerate(occurrences, start=1):
            if len(values) != len(ids):
                raise ValueError(f"Header sample length mismatch: {key}")
            rows.extend({"sample_id": gsm, "field": key, "occurrence": occurrence,
                         "raw_value": value} for gsm, value in zip(ids, values))
    return ids, samples, series, pd.DataFrame(rows)


def normalize_samples(acc: str, ids: list[str], samples: dict):
    records = []
    for i, gsm in enumerate(ids):
        characteristics = {}
        for values in samples.get("characteristics_ch1", []):
            key, separator, value = values[i].partition(":")
            if separator:
                if key.strip().lower() in characteristics:
                    raise ValueError(f"Repeated characteristic name {key}: {gsm}")
                characteristics[key.strip().lower()] = value.strip()
        title = samples["title"][0][i]
        origin = samples.get("source_name_ch1", [[""] * len(ids)])[0][i]
        text = (title + " " + origin).lower()
        if acc == "GSE125989":
            group = "brain_metastasis" if characteristics["origin"] == "brain" else "primary_breast"
            pair_id = characteristics["paired sample"]
            patient_id = f"{acc}_P{int(pair_id):02d}"
            er = characteristics.get("er-by-gene", "")
            her2 = characteristics.get("her2-by-gene", "")
        elif acc == "GSE43837":
            if "brain" in text:
                group = "brain_metastasis"
            elif "primary" in text:
                group = "primary_breast"
            else:
                raise ValueError(f"Unclassified sample: {gsm}: {text}")
            pair_id = ""
            # Unique sample-level ID only; GEO does not provide patient pairing.
            patient_id = gsm
            er, her2 = characteristics.get("er status", ""), characteristics.get("her2 status", "")
        elif acc == "GSE2034":
            group = "primary_breast"
            patient_id, pair_id, er, her2 = gsm, "", "", ""
        else:
            relapse = characteristics.get("site of relapse (brain or other)", characteristics.get("site of relapse", "")).lower()
            if relapse not in {"brain", "brain+other", "other", "local"}:
                raise ValueError(f"Unexpected relapse label: {gsm}: {relapse}")
            group = ("brain_including_other" if relapse in {"brain", "brain+other"}
                     else "local_relapse" if relapse == "local" else "other_relapse")
            patient_id, pair_id, er, her2 = gsm, "", "", ""
        record = {"sample_id": gsm, "dataset": acc, "platform": REGISTRY[acc]["platform"],
                  "group": group, "patient_id": patient_id, "pair_id": pair_id,
                  "title": title, "source_name": origin,
                  "er_status_raw": er, "her2_status_raw": her2,
                  "age_raw": characteristics.get("age", ""),
                  "relapse_site_raw": characteristics.get("site of relapse (brain or other)", characteristics.get("site of relapse", "")),
                  "survival_time_months_raw": characteristics.get("survival time (months)", ""),
                  "event_status": "", "time_endpoint_validated": False,
                  "design": REGISTRY[acc]["design"],
                  "characteristics_json": json.dumps(characteristics, ensure_ascii=False)}
        records.append(record)
    frame = pd.DataFrame(records)
    if len(frame) != REGISTRY[acc]["n"]:
        raise ValueError(f"Expected {REGISTRY[acc]['n']} samples for {acc}, got {len(frame)}")
    if acc == "GSE125989":
        counts = frame.groupby(["pair_id", "group"]).size()
        if frame.pair_id.nunique() != 16 or len(counts) != 32 or not (counts == 1).all():
            raise ValueError("Incomplete or duplicated matched pairs")
    return frame


def extract_2034_clinical(root: Path = ROOT):
    """Extract the explicitly named original GEO series clinical table by GSM ID."""
    path = root / "raw" / "GSE2034" / "GSE2034_family.soft.gz"
    rows = []
    in_clinical = False
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            if line.startswith("!series_table_begin"):
                in_clinical = "Patient clinical parameters" in line
            elif in_clinical and line.startswith("!series_table_end"):
                break
            elif in_clinical:
                rows.append(line)
    if not rows:
        raise ValueError("Named Patient clinical parameters table absent from original SOFT")
    original = pd.read_csv(io.StringIO("".join(rows)), sep="\t", dtype=str)
    if len(original) != 286 or original["GEO asscession number"].duplicated().any():
        raise ValueError("Incomplete/duplicated GSE2034 clinical table")
    clinical = original.rename(columns={
        "GEO asscession number": "sample_id", "PID": "patient_id_raw",
        "time to relapse or last follow-up (months)": "time_months",
        "relapse (1=True)": "event", "ER Status": "er_status_raw",
        "Brain relapses (1=yes, 0=no)": "brain_relapse_flag_raw",
        "lymph node status": "lymph_node_status_raw"})
    clinical["time_months"] = pd.to_numeric(clinical["time_months"], errors="raise")
    clinical["event"] = pd.to_numeric(clinical["event"], errors="raise")
    if not clinical.event.isin([0, 1]).all() or not (clinical.time_months > 0).all():
        raise ValueError("Invalid GSE2034 event/time")
    clinical["time"] = clinical["time_months"]
    clinical["patient_id"] = clinical["patient_id_raw"]
    if clinical.patient_id.duplicated().any():
        raise ValueError("Non-unique GSE2034 patient ID")
    clinical["endpoint"] = "distant_relapse_free_survival"
    clinical["time_unit"] = "months"
    clinical["time_endpoint_validated"] = True
    clinical["source_table"] = "GSE2034_family.soft.gz :: Patient clinical parameters header descriptions"
    return original, clinical


def inspect_table(path: Path, kind: str):
    begin = "!series_matrix_table_begin" if kind == "series_matrix" else "!platform_table_begin"
    end = "!series_matrix_table_end" if kind == "series_matrix" else "!platform_table_end"
    start = False
    n_rows = 0
    header = None
    seen_ids = set()
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            if row[0] == begin:
                start = True
                continue
            if row[0] == end:
                if header is None or n_rows == 0:
                    raise ValueError(f"Empty GEO table {path}")
                return {"table_rows": n_rows, "table_columns": len(header), "table_header": header}
            if start and header is None:
                header = row
            elif start:
                if len(row) != len(header):
                    raise ValueError(f"Ragged GEO table {path}: row {n_rows + 1}")
                if row[0] in seen_ids:
                    raise ValueError(f"Duplicate GEO probe ID {row[0]}")
                seen_ids.add(row[0])
                n_rows += 1
    raise ValueError(f"No complete table markers in {path}")


def prepare(root: Path):
    now = datetime.now(timezone.utc).isoformat()
    metadata = root / "metadata"
    manifests = root / "manifests"
    metadata.mkdir(parents=True, exist_ok=True)
    manifests.mkdir(parents=True, exist_ok=True)
    files, all_samples, summaries = [], [], []
    for item in registry_files(root, include_family=False,include_atlas=False):
        info = {**{k: v for k, v in item.items() if k != "path"},
                "relative_path": item["path"].relative_to(root).as_posix(),
                "validated_at_utc": now, **verify_gzip(item["path"]),
                **inspect_table(item["path"], item["kind"])}
        files.append(info)
        if item["kind"] != "series_matrix":
            continue
        acc = item["accession"]
        ids, sample, series, raw = read_series_header(item["path"])
        if info["table_header"][1:] != ids:
            raise ValueError(f"Expression columns and metadata differ: {acc}")
        frame = normalize_samples(acc, ids, sample)
        if acc == "GSE2034":
            verify_gzip(root / "raw" / acc / "GSE2034_family.soft.gz")
            original_clinical, clinical = extract_2034_clinical(root)
            original_clinical.to_csv(metadata / "GSE2034_original_clinical.tsv", sep="\t", index=False)
            clinical.to_csv(metadata / "GSE2034_clinical.tsv", sep="\t", index=False)
            frame = frame.drop(columns=["er_status_raw", "time_endpoint_validated", "patient_id"]).merge(
                clinical, on="sample_id", how="left", validate="one_to_one")
            if frame.time_months.isna().any():
                raise ValueError("Clinical/expression GSM mismatch in GSE2034")
            contract = {
                "endpoint": "distant_relapse_free_survival", "time_origin": "surgery", "time_unit": "months",
                "event_definition": "Original GEO clinical relapse=1 denotes distant relapse; 0 denotes no distant relapse at last follow-up. This is not brain-metastasis-specific survival.",
                "source": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2034/soft/GSE2034_family.soft.gz",
                "time_origin_evidence": "Primary-study reanalysis experimental procedures defines metastasis-free survival from surgery to metastasis diagnosis for these cohorts: https://pmc.ncbi.nlm.nih.gov/articles/PMC2749247/",
                "time_unit_evidence": "GEO original named clinical table column: time to relapse or last follow-up (months)",
                "event_definition_evidence": "GEO Series summary specifies 180 relapse-free node-negative patients and 106 patients with distant metastasis; clinical column relapse (1=True). https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034",
                "event_column": "event", "time_column": "time", "patient_id_column": "patient_id",
                "raw_column_mapping": {"time": "time to relapse or last follow-up (months)", "event": "relapse (1=True)", "patient_id": "PID", "sample_id": "GEO asscession number"},
                "brain_relapse_flag_limitation": "Brain relapses flag is retained separately; no independently verified time-to-brain recurrence is available."
            }
            (metadata / "GSE2034_endpoint.json").write_text(json.dumps(contract, indent=2), encoding="utf-8")
        raw.to_csv(metadata / f"{acc}_raw_sample_metadata.tsv", sep="\t", index=False)
        frame.to_csv(metadata / f"{acc}_samples.tsv", sep="\t", index=False)
        (metadata / f"{acc}_series_metadata.json").write_text(
            json.dumps(series, ensure_ascii=False, indent=2), encoding="utf-8")
        all_samples.append(frame)
        summaries.append({"accession": acc, **REGISTRY[acc], "source":
                          f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}",
                          "observed_groups": dict(Counter(frame.group)),
                          "probe_rows": info["table_rows"]})
        print(f"{acc}: {len(frame)} samples, {info['table_rows']} probes, {dict(Counter(frame.group))}")
    family = root / "raw" / "GSE2034" / "GSE2034_family.soft.gz"
    try:
        family_status = {**verify_gzip(family), "status": "complete"}
    except (OSError, EOFError, ValueError) as exc:
        family_status = {"bytes": family.stat().st_size if family.exists() else 0,
                         "expected_bytes": 65256217, "gzip_crc_verified": False,
                         "status": "incomplete_do_not_use", "error": str(exc)}
    files.append({"accession": "GSE2034", "kind": "family_soft_clinical_source",
                  "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2034/soft/GSE2034_family.soft.gz",
                  "relative_path": family.relative_to(root).as_posix(), "validated_at_utc": now,
                  **family_status})
    # The 2026 atlas provides actual BCBM expression, but no public OS fields in
    # the GEO header. Preserve that absence rather than manufacturing endpoints.
    atlas_matrix = root / "raw" / "GSE322943" / "GSE322943_series_matrix.txt.gz"
    if atlas_matrix.exists():
        ids, sample, series, raw = read_series_header(atlas_matrix)
        if len(ids) != 100:
            raise ValueError("Expected 100 GSE322943 BCBM samples")
        atlas = []
        for i, gsm in enumerate(ids):
            ch = dict(x[i].split(":", 1) for x in sample["characteristics_ch1"])
            ch = {k.strip().lower(): v.strip() for k, v in ch.items()}
            atlas.append({"sample_id": gsm, "dataset": "GSE322943", "title": sample["title"][0][i],
                          "group": "brain_metastasis", "age_raw": ch.get("age", ""),
                          "gender_raw": ch.get("gender", ""), "location_raw": ch.get("location", ""),
                          "batch_raw": ch.get("batch", ""), "event_status": "",
                          "time_endpoint_validated": False, "characteristics_json": json.dumps(ch)})
        atlas = pd.DataFrame(atlas)
        raw.to_csv(metadata / "GSE322943_raw_sample_metadata.tsv", sep="\t", index=False)
        atlas.to_csv(metadata / "GSE322943_samples.tsv", sep="\t", index=False)
        all_samples.append(atlas)
        (metadata / "GSE322943_series_metadata.json").write_text(json.dumps(series, indent=2), encoding="utf-8")
        files.append({"accession": "GSE322943", "kind": "metadata_only_matrix", "url":
                      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322943/matrix/GSE322943_series_matrix.txt.gz",
                      "relative_path": atlas_matrix.relative_to(root).as_posix(), "validated_at_utc": now,
                      **verify_gzip(atlas_matrix)})
        counts = root / "raw" / "GSE322943" / "GSE322943_counts.xlsx"
        if counts.exists():
            with zipfile.ZipFile(counts) as archive:
                bad = archive.testzip()
                if bad:
                    raise ValueError(f"Invalid XLSX member: {bad}")
            files.append({"accession": "GSE322943", "kind": "bulk_counts_xlsx", "url":
                          "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322943/suppl/GSE322943_UKHD-NCH-Breast-Cancer-Brain-Metastases-discovery-cohort_counts.xlsx",
                          "relative_path": counts.relative_to(root).as_posix(), "validated_at_utc": now,
                          "bytes": counts.stat().st_size, "sha256": hashlib.sha256(counts.read_bytes()).hexdigest(),
                          "xlsx_zip_crc_verified": True, "clinical_endpoint_status": "unavailable_in_GEO_header"})
        summaries.append({"accession": "GSE322943", "n": 100, "platform": "GPL24676", "scale": "RNAseq_gene_counts",
                          "role": "BCBM_expression_description_pending_clinical_linkage", "pmid": "42049023",
                          "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE322943",
                          "limitations": "Public counts and GEO metadata; no OS/event fields; clinical supplements not retrieved (publisher HTTP403); raw reads require GHGA controlled access"})
    pd.concat(all_samples, ignore_index=True).to_csv(metadata / "all_samples.tsv", sep="\t", index=False)
    (manifests / "download_manifest.json").write_text(
        json.dumps({"schema_version": 1, "files": files}, ensure_ascii=False, indent=2), encoding="utf-8")
    (manifests / "dataset_registry.json").write_text(
        json.dumps(summaries, ensure_ascii=False, indent=2), encoding="utf-8")
    pd.DataFrame([{k: v for k, v in x.items() if k != "table_header"} for x in files]).to_csv(
        manifests / "download_manifest.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--download", action="store_true", help="Download missing/invalid files, then validate all files")
    args = parser.parse_args()
    if args.download:
        for item in registry_files(args.root):
            download(item)
    prepare(args.root)


if __name__ == "__main__":
    main()
