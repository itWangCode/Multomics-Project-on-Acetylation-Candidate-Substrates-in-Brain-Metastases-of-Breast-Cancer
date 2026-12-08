"""Create a full local inventory without altering any scientific inputs."""
from pathlib import Path
from datetime import datetime, timezone
import csv
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]


def main():
    records=[]
    for directory in ("data","code","configs","knowledge_base","reports","results"):
        for path in sorted((ROOT/directory).rglob("*")):
            if not path.is_file() or "__pycache__" in path.parts:continue
            digest=hashlib.sha256()
            with path.open("rb") as handle:
                while block:=handle.read(8*1024*1024):digest.update(block)
            records.append({"path":path.relative_to(ROOT).as_posix(),"category":directory,
                "bytes":path.stat().st_size,"sha256":digest.hexdigest()})
    out=ROOT/"manifests";out.mkdir(exist_ok=True)
    with (out/"file_inventory.tsv").open("w",encoding="utf-8",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=["path","category","bytes","sha256"],delimiter="\t")
        writer.writeheader();writer.writerows(records)
    summary={"created_utc":datetime.now(timezone.utc).isoformat(),"files":len(records),
        "input_files":sum(x["category"]=="data" for x in records),
        "input_bytes":sum(x["bytes"] for x in records if x["category"]=="data"),
        "scope":"Delivered inputs, code, configs, reports, results and knowledge base; SHA verifies local bytes, not biological truth or upstream authenticity"}
    (out/"inventory_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps(summary))


if __name__=="__main__":main()
