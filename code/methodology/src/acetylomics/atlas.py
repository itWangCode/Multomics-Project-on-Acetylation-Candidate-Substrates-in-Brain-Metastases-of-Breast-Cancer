"""Descriptive bulk-count atlas analysis without fabricated controls/endpoints.

The workbook is immutable. GEO library IDs, versioned Ensembl IDs, full-count
library sizes and explicit local annotation are checked before deriving scores.
"""
from __future__ import annotations

import csv
import gzip
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd
from scipy import stats

from .stats import bh, percentile_expression, rank_module


def read_count_workbook(path, sheet=None):
    """Read numeric, nonnegative, integer-valued counts; reject Excel formulas.

    Read-only openpyxl supports auditing 5.8 million count cells without editing
    the supplied workbook. No cached formula result is accepted as a count.
    """
    import openpyxl
    book = openpyxl.load_workbook(path, read_only=True, data_only=False)
    try:
        if sheet is None:
            if len(book.worksheets) != 1:
                raise ValueError("Choose the count worksheet explicitly for a multi-sheet workbook")
            ws = book.worksheets[0]
        else:
            ws = book[sheet]
        rows = ws.iter_rows(values_only=True)
        header = next(rows)
        samples = [str(x) for x in header[1:]]
        if any(x in ("None", "") for x in samples) or len(set(samples)) != len(samples):
            raise ValueError("Missing or duplicated count sample IDs")
        values = np.empty((ws.max_row - 1, len(samples)), dtype=np.uint64)
        genes, max_count, n_numeric_cells = [], 0, 0
        for row_i, row in enumerate(rows):
            if row[0] is None or not str(row[0]).strip():
                raise ValueError(f"Missing gene ID at Excel row {row_i + 2}")
            if len(row) != len(samples) + 1:
                raise ValueError("Ragged count workbook")
            if any(isinstance(x,(bool,np.bool_)) for x in row[1:]):
                raise ValueError(f"Boolean is not a count: Excel row {row_i + 2}")
            a = np.asarray(row[1:])
            if a.dtype.kind not in "iuf":
                raise ValueError(f"Non-numeric count, formula, blank or boolean at Excel row {row_i + 2}")
            a = a.astype(np.float64)
            if not np.isfinite(a).all() or (a < 0).any() or not (a == np.floor(a)).all():
                raise ValueError(f"Counts must be finite, nonnegative integers: Excel row {row_i + 2}")
            if (a >= 2**53).any():
                raise ValueError("Count exceeds exact integer precision of XLSX numeric cells")
            genes.append(str(row[0]))
            values[row_i] = a.astype(np.uint64)
            max_count = max(max_count, int(a.max()))
            n_numeric_cells += len(a)
        if len(genes) != ws.max_row - 1:
            raise ValueError("Worksheet dimensions do not match the complete count rows")
        if len(set(genes)) != len(genes):
            raise ValueError("Duplicate raw gene IDs")
        counts = pd.DataFrame(values, index=pd.Index(genes, name="original_gene_id"), columns=samples)
        stable = pd.Index([strip_ensembl_version(g) for g in genes])
        valid_stable = stable[stable.notna()]
        if valid_stable.has_duplicates:
            raise ValueError("Distinct count rows collapse to the same Ensembl stable ID; resolve before summing")
        if (counts.sum(axis=0) == 0).any():
            raise ValueError("Zero-library sample")
        report = dict(worksheets=book.sheetnames, selected_sheet=ws.title,
            workbook_rows=ws.max_row, workbook_columns=ws.max_column, count_genes=len(genes),
            count_samples=len(samples), numeric_count_cells_validated=n_numeric_cells,
            counts_nonnegative_integer=True, formulas_allowed=False, maximum_count=max_count,
            valid_ensembl_gene_ids=int(stable.notna().sum()),
            versioned_ensembl_ids=sum(bool(re.fullmatch(r"ENSG\d{11}\.\d+",g)) for g in genes),
            nonstandard_ids=[g for g in genes if strip_ensembl_version(g) is None])
        return counts, report
    finally:
        book.close()


def strip_ensembl_version(identifier):
    """Strip only an explicit numeric Ensembl version; never guess other IDs."""
    match = re.fullmatch(r"(ENSG\d{11})(?:\.\d+)?", str(identifier))
    return match.group(1) if match else None


def read_geo_libraries(path, expected_tissue="BCBM", expected_samples=100):
    """Parse official library-name annotations without sample-order assumptions."""
    opener = gzip.open if str(path).endswith(".gz") else open
    fields = {}
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            row = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"))
            key = row[0][1:]
            fields.setdefault(key, []).append(row[1:])
    required = ["Sample_geo_accession", "Sample_title", "Sample_description", "Sample_source_name_ch1", "Sample_organism_ch1"]
    if any(k not in fields for k in required):
        raise ValueError("Official sample/library metadata missing")
    n = len(fields["Sample_geo_accession"][0])
    if expected_samples is not None and n != expected_samples:
        raise ValueError(f"Expected {expected_samples} official libraries, found {n}")
    if any(len(row) != n for rows in fields.values() for row in rows):
        raise ValueError("Inconsistent GEO sample metadata lengths")
    descriptions = fields["Sample_description"]
    library_rows = [r for r in descriptions if all(str(x).startswith("Library name: ") for x in r)]
    if len(library_rows) != 1:
        raise ValueError("Need one explicit official Library name row; no fuzzy sample matching")
    libraries = [x.removeprefix("Library name: ") for x in library_rows[0]]
    table = pd.DataFrame({"sample_id":libraries,"geo_accession":fields["Sample_geo_accession"][0],
        "specimen_id":fields["Sample_title"][0],"source_name":fields["Sample_source_name_ch1"][0],
        "organism":fields["Sample_organism_ch1"][0]})
    for col in ["sample_id", "geo_accession", "specimen_id"]:
        if table[col].isna().any() or table[col].duplicated().any():
            raise ValueError(f"Missing or repeated GEO {col}; independence/sample mapping unresolved")
    if not table.organism.eq("Homo sapiens").all():
        raise ValueError("Nonhuman sample in human BCBM cohort")
    if expected_tissue is not None and not table.source_name.eq(expected_tissue).all():
        raise ValueError("Do not mix non-BCBM tissue in this atlas")
    for row in fields.get("Sample_characteristics_ch1", []):
        split = [x.split(": ",1) for x in row]
        if not all(len(x)==2 for x in split) or len({x[0] for x in split}) != 1:
            raise ValueError("Unstructured or inconsistent characteristics row")
        key = split[0][0].lower().replace(" ","_")
        if key in table:
            raise ValueError("Repeated characteristic requires explicit resolution: "+key)
        table[key] = [x[1] for x in split]
    if "age" in table:
        table["age"] = pd.to_numeric(table.age,errors="raise")
        if not table.age.between(0,120).all():
            raise ValueError("Invalid age")
    return table.set_index("sample_id",drop=False), fields


def align_libraries(counts, samples):
    if counts.columns.has_duplicates or samples.index.has_duplicates:
        raise ValueError("Sample/library identifiers must be unique before alignment")
    if set(counts.columns) != set(samples.index):
        raise ValueError("Workbook libraries differ from official GEO IDs: " + str({
            "missing_from_counts": sorted(set(samples.index)-set(counts.columns)),
            "missing_from_metadata": sorted(set(counts.columns)-set(samples.index))}))
    return samples.loc[counts.columns].copy()


def local_hpa_mapping(path):
    """Use existing local HPA Gene/Gene name annotation, not an implicit API."""
    with zipfile.ZipFile(path) as archive:
        files = [x for x in archive.namelist() if x.endswith(".tsv")]
        if len(files) != 1:
            raise ValueError("Choose the HPA annotation member explicitly")
        with archive.open(files[0]) as f:
            a = pd.read_csv(f,sep="\t",usecols=["Gene","Gene name"],dtype=str).drop_duplicates()
    a = a.rename(columns={"Gene":"ensembl_stable_id","Gene name":"gene_symbol"})
    valid = a.ensembl_stable_id.str.fullmatch(r"ENSG\d{11}").fillna(False) & a.gene_symbol.str.fullmatch(r"[A-Za-z][A-Za-z0-9.-]*").fillna(False)
    bad = a[~valid].copy()
    a = a[valid].copy()
    ambiguous = a.groupby("ensembl_stable_id").gene_symbol.nunique()
    ambiguous = ambiguous[ambiguous > 1].index
    conflicts = a[a.ensembl_stable_id.isin(ambiguous)].copy()
    clean = a[~a.ensembl_stable_id.isin(ambiguous)].drop_duplicates("ensembl_stable_id")
    mapping = clean.set_index("ensembl_stable_id").gene_symbol
    return mapping, conflicts, bad


def map_counts_to_symbols(counts, annotation):
    """Map validated ENSG IDs; sum distinct stable IDs with the same symbol.

    Full-library totals must be taken from the original rows before mapping, so
    unmapped genes do not change normalization denominators.
    """
    table = pd.DataFrame({"original_gene_id":counts.index,
        "ensembl_stable_id":[strip_ensembl_version(g) for g in counts.index]})
    table["gene_symbol"] = table.ensembl_stable_id.map(annotation)
    table["mapping_status"] = np.where(table.ensembl_stable_id.isna(),"unsupported_id_format",
        np.where(table.gene_symbol.isna(),"not_in_local_annotation","mapped"))
    valid = table.gene_symbol.notna()
    mapped = counts.loc[table.loc[valid,"original_gene_id"]].copy()
    mapped.index = table.loc[valid,"gene_symbol"].to_numpy()
    mapped = mapped.groupby(level=0,sort=True).sum()
    mapped.index.name = "gene_symbol"
    return mapped, table


def normalize_full_library(original_counts, mapped_counts):
    library = original_counts.sum(axis=0).astype(float)
    if not (library > 0).all() or not mapped_counts.columns.equals(library.index):
        raise ValueError("Invalid full-library totals or sample alignment")
    cpm = mapped_counts.astype(float).div(library,axis=1)*1e6
    logcpm = np.log2(1+cpm)
    return cpm,logcpm,library


def describe_atlas(original_counts, mapped_counts, samples, signature, excluded=("TAZ",)):
    """Predefined descriptive module/SPP1 analyses; no survival claims."""
    samples=align_libraries(original_counts,samples)
    cpm,logcpm,library=normalize_full_library(original_counts,mapped_counts)
    original_signature=sorted(set(signature))
    eligible=sorted(set(original_signature)-set(excluded))
    # Fixed mapped annotation universe, identical across all samples. Ranks are
    # computed within each sample; outcomes and clinical groups are not consulted.
    ranks=percentile_expression(logcpm,list(logcpm.index))
    module,present=rank_module(ranks,eligible,min_coverage=.8)
    coverage=pd.DataFrame({"prior_gene":original_signature})
    coverage["excluded_by_identifier_policy"]=coverage.prior_gene.isin(excluded)
    coverage["mapped_in_count_matrix"]=coverage.prior_gene.isin(mapped_counts.index)
    coverage["used_for_module"]=coverage.prior_gene.isin(present)
    qc=pd.DataFrame(index=original_counts.columns)
    qc.index.name="sample_id"
    qc["full_library_counts"]=library
    qc["detected_count_rows"]=original_counts.gt(0).sum(axis=0)
    qc["detected_mapped_genes"]=mapped_counts.gt(0).sum(axis=0)
    qc["mapped_count_fraction"]=mapped_counts.sum(axis=0)/library
    qc["top10_count_fraction"]=np.sort(original_counts.to_numpy(),axis=0)[-10:].sum(axis=0)/library
    mitochondrial=[g for g in mapped_counts.index if g.startswith("MT-")]
    qc["mitochondrial_fraction"]=mapped_counts.loc[mitochondrial].sum(axis=0)/library if mitochondrial else np.nan
    result=samples.join(qc.drop(columns=[],errors="ignore"))
    result["substrate109_mean_rank_percentile"]=module
    result["substrate109_mean_log2CPM"]=logcpm.loc[present].mean(axis=0)
    result["substrate109_detected_genes"]=mapped_counts.loc[present].gt(0).sum(axis=0)
    if "SPP1" not in mapped_counts.index:
        raise ValueError("SPP1 has no reliable mapped count row")
    result["SPP1_raw_counts"]=mapped_counts.loc["SPP1"]
    result["SPP1_CPM"]=cpm.loc["SPP1"]
    result["SPP1_log2CPM"]=logcpm.loc["SPP1"]
    # These are the only prespecified associations. QC associations describe
    # possible technical confounding; their BH family is separated from biology.
    tests=[]
    for field,family in [("SPP1_log2CPM","predefined_biological_association"),
                         ("full_library_counts","technical_QC"),("detected_count_rows","technical_QC")]:
        valid=result[["substrate109_mean_rank_percentile",field]].dropna()
        if len(valid)<3 or valid.nunique().min()<2:
            tests.append(dict(variable=field,family=family,n=len(valid),spearman_rho=np.nan,p_value=np.nan))
        else:
            test=stats.spearmanr(valid.iloc[:,0],valid.iloc[:,1])
            tests.append(dict(variable=field,family=family,n=len(valid),spearman_rho=float(test.statistic),p_value=float(test.pvalue)))
    associations=pd.DataFrame(tests)
    associations["fdr_within_prespecified_family"]=associations.groupby("family").p_value.transform(lambda x:bh(x.to_numpy()))
    associations["independence_assumption"]="unique specimen IDs; repeated-patient linkage not provided in GEO metadata"
    return result,coverage,associations,logcpm
