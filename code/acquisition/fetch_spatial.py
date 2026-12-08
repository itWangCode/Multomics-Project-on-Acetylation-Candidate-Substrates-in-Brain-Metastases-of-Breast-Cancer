"""Atomic, resumable acquisition of the verified human BCBM Visium sample."""
from pathlib import Path
import hashlib
import json
import subprocess
import tarfile
import argparse
import os
import h5py

ROOT=Path(__file__).resolve().parents[2]
DEST=ROOT/"data/spatial/bcbm/GSE179572"
URLS={
 "GSM5420753_filtered_feature_bc_matrix.h5":"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5420nnn/GSM5420753/suppl/GSM5420753_filtered_feature_bc_matrix.h5",
 "GSM5420753_spatial.tar.gz":"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5420nnn/GSM5420753/suppl/GSM5420753_spatial.tar.gz",
 "GSM5420753_family.soft":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5420753&targ=self&form=text&view=full"
}
EXPECTED={"GSM5420753_filtered_feature_bc_matrix.h5":10943176,"GSM5420753_spatial.tar.gz":18905643}


def validate(path, name=None):
    name=name or path.name
    if name in EXPECTED and path.stat().st_size!=EXPECTED[name]:
        raise ValueError(f"Incorrect GEO filelist size: {path}")
    if name.endswith(".h5"):
        with h5py.File(path,"r") as f:
            if tuple(f['matrix/shape'][:])!=(36601,4342):raise ValueError("Unexpected count dimensions")
    elif name.endswith(".tar.gz"):
        with tarfile.open(path,"r:gz") as t:
            # Fully read for gzip CRC and each image/coordinate stream, without path extraction.
            for member in t.getmembers():
                if member.isfile():
                    h=t.extractfile(member)
                    while h.read(1024*1024):pass
    elif "primary tumor: breast carcinoma" not in path.read_text(encoding="utf-8"):
        raise ValueError("Unverified sample provenance")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download",action="store_true",help="Fetch missing files; default is offline verification")
    args=parser.parse_args()
    DEST.mkdir(parents=True,exist_ok=True);records=[]
    for name,url in URLS.items():
        path=DEST/name
        if not path.exists():
            if not args.download:raise FileNotFoundError(f"Missing {path}; rerun with --download to acquire public files")
            part=path.with_name(name+".part")
            subprocess.run(["curl.exe" if os.name=="nt" else "curl","-L","--fail","--retry","3","--max-time","600","-C","-","-o",str(part),url],check=True)
            validate(part,name)
            part.replace(path)
        validate(path)
        digest=hashlib.sha256()
        with path.open("rb") as handle:
            while chunk:=handle.read(1024*1024):digest.update(chunk)
        h=digest.hexdigest()
        records.append({"path":str(path.relative_to(ROOT)),"url":url,"bytes":path.stat().st_size,"sha256":h,"validated":True})
    manifests=ROOT/"manifests";manifests.mkdir(exist_ok=True)
    (manifests/"spatial_downloads.json").write_text(json.dumps(records,indent=2),encoding="utf-8")
    print("Verified human BCBM Visium: 3 files")


if __name__=="__main__":main()
