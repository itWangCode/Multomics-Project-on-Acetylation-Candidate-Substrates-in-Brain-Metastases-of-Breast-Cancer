"""Remove only verified empty former folders after non-overwriting migration."""
from pathlib import Path
import json
import shutil
ROOT=Path(__file__).resolve().parents[2]
WORKSPACE=ROOT.parent
FORMER=(".runtime","acquisition","audit_bulk","audit_single_spatial","configs","data","datasets","inputs","logs","results","temp")


def main():
    records=[]
    for name in FORMER:
        old=(WORKSPACE/name).resolve()
        if old.parent!=WORKSPACE.resolve():raise ValueError("Unexpected workspace target")
        if not old.exists():continue
        for cache in sorted(old.rglob("__pycache__")):
            dest=ROOT/"code/archived_bytecode"/name/cache.relative_to(old)
            if dest.exists():raise FileExistsError(dest)
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.move(str(cache),str(dest))
            records.append({"action":"preserve_generated_cache","from":str(cache.relative_to(WORKSPACE)),"to":str(dest.relative_to(ROOT))})
        remaining=[p for p in old.rglob("*") if p.is_file()]
        if remaining:raise ValueError(f"Unclassified files remain outside BCMC: {remaining}")
        for directory in sorted([p for p in old.rglob("*") if p.is_dir()],key=lambda x:len(x.parts),reverse=True):directory.rmdir()
        old.rmdir() # Empty-directory removal only; never recursive deletion.
        records.append({"action":"remove_verified_empty_directory","from":name})
    (ROOT/"manifests/layout_cleanup.json").write_text(json.dumps(records,indent=2),encoding="utf-8")
    print(f"BCMC consolidation complete: {len(records)} recorded empty-directory/cache actions")


if __name__=="__main__":main()
