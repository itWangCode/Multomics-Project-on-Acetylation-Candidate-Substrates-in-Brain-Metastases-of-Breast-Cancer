"""One-time, non-overwriting migration of the supplied project into BCMC.

Every move is constrained to this workspace and recorded. No recursive deletion.
Run only after active analysis/download workers have finished their writes.
"""
from pathlib import Path
import json
import shutil

ROOT=Path(__file__).resolve().parents[2]
WORKSPACE=ROOT.parent
MOVES=[
 ("inputs/article_supp","data/references/article_supp"),
 ("inputs/derived","data/references/derived"),
 ("inputs/resources","data/references/resources"),
 ("data/GEO/GSE17536","data/bulk/coad/raw/GSE17536"),
 ("data/GEO/GSE29621","data/bulk/coad/raw/GSE29621"),
 ("data/GEO/GSE236581","data/single_cell/coad/raw/GSE236581"),
 ("datasets/bcbm/raw","data/bulk/bcbm/raw"),
 ("datasets/bcbm/metadata","data/bulk/bcbm/metadata"),
 ("datasets/bcbm/manifests","data/bulk/bcbm/manifests"),
 ("datasets/bcbm/processed","data/bulk/bcbm/processed"),
 ("datasets/bcbm/sc_spatial/GSE186344","data/single_cell/bcbm/GSE186344"),
 ("acquisition","code/acquisition"),
 ("scripts","code/legacy"),
 (".runtime/R-library","environment/R-library"),
]


def move_tree(source,dest,records):
    source=source.resolve();dest=dest.resolve()
    if not source.is_relative_to(WORKSPACE) or not dest.is_relative_to(ROOT):
        raise ValueError("Move escaped verified workspace/root")
    if not source.exists():return
    if dest.exists() and source.is_dir():
        for child in source.iterdir():move_tree(child,dest/child.name,records)
        return
    if dest.exists():raise FileExistsError(f"Refusing overwrite: {dest}")
    dest.parent.mkdir(parents=True,exist_ok=True)
    shutil.move(str(source),str(dest))
    records.append({"from":str(source.relative_to(WORKSPACE)),"to":str(dest.relative_to(ROOT))})


def main():
    records=[]
    for source,dest in MOVES:move_tree(WORKSPACE/source,ROOT/dest,records)
    for path in (WORKSPACE/"data/processed").glob("*.qs2"):
        kind="bulk" if path.name.startswith("coad_") else "spatial" if path.name.startswith("st_") else "single_cell"
        move_tree(path,ROOT/f"data/{kind}/coad/processed"/path.name,records)
    # Preserve any unrecognized input in an explicitly named review folder, never discard it.
    for path in (WORKSPACE/"data").rglob("*"):
        if path.is_file():move_tree(path,ROOT/"data/imported_unclassified"/path.relative_to(WORKSPACE/"data"),records)
    path=ROOT/"manifests/layout_migration.json"
    old=json.loads(path.read_text(encoding="utf-8")) if path.exists() else []
    path.write_text(json.dumps(old+records,ensure_ascii=False,indent=2),encoding="utf-8")
    print(f"Moved {len(records)} items; no input overwritten")


if __name__=="__main__":main()
