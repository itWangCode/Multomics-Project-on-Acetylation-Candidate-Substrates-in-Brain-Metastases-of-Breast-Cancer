"""Run the analyses supported by the delivered public data, with per-stage logs."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import json
import os
import shutil
import subprocess
import sys
import importlib.util
ROOT=Path(__file__).resolve().parents[1]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download",action="store_true",help="Explicitly fetch missing registered public data")
    parser.add_argument("--stages",nargs="+",help="Run selected stage names instead of all supported stages")
    args=parser.parse_args()
    r=shutil.which("Rscript")
    qa_python=os.environ.get("BCMC_QA_PYTHON",sys.executable)
    bundled=Path.home()/".cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
    if "BCMC_QA_PYTHON" not in os.environ and importlib.util.find_spec("pypdf") is None and bundled.exists():
        qa_python=str(bundled)
    stages={
      "verify_geo":[sys.executable,"code/acquisition/fetch_bcbm.py"],
      "verify_spatial":[sys.executable,"code/acquisition/fetch_spatial.py"],
      "verify_single_cell":[sys.executable,"code/single_cell/download_bcbm_sc.py","--root",str(ROOT)],
      "bulk":[sys.executable,"code/runners/run_bcbm.py"],
      "relapse_transfer":[sys.executable,"code/runners/evaluate_relapse_transfer.py"],
      "relapse_survival":[sys.executable,"code/runners/run_relapse_survival.py"],
      "atlas":[sys.executable,"code/runners/analyze_bcbm_atlas.py"],
      "spatial":[sys.executable,"code/runners/run_bcbm_spatial.py"],
      "single_cell":[sys.executable,"code/single_cell/run_bcbm_sc.py","--root",str(ROOT)],
      "cptac":[sys.executable,"code/runners/validate_cptac.py"],
      "coad_integrity":[r or "Rscript","code/audit_bulk/audit_cohort_integrity.R"],
      "coad":[r or "Rscript","code/audit_bulk/run_coad_validation.R"],
      "coad_figures":[sys.executable,"code/runners/render_coad_figures.py"],
      "tests":[sys.executable,"-m","unittest","discover","-s","code/methodology/tests","-v"],
      "figure_quality":[qa_python,"code/runners/verify_figures.py","--render"],
      "report":[sys.executable,"code/runners/build_report.py"],
      "inventory":[sys.executable,"code/runners/inventory_project.py"]}
    if args.download:
        for name in ("verify_geo","verify_spatial","verify_single_cell"):stages[name].append("--download")
    selected=args.stages or list(stages)
    if set(selected)-set(stages):parser.error("Unknown stages: "+str(set(selected)-set(stages)))
    if any(x in selected for x in ("coad","coad_integrity")) and not r:
        parser.error("Rscript not found; install R or run only available Python stages")
    env=os.environ.copy();env["BCMC_PROJECT_ROOT"]=str(ROOT)
    for name in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):env[name]="1"
    logs=ROOT/"logs";logs.mkdir(exist_ok=True);status=[]
    status_path=logs/"pipeline_status.json"
    previous=json.loads(status_path.read_text(encoding="utf-8")) if status_path.exists() else []
    latest={entry["stage"]:entry for entry in previous}
    runs=logs/"pipeline_runs";runs.mkdir(exist_ok=True)
    run_id=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    if previous:(runs/f"before_{run_id}.json").write_text(json.dumps(previous,ensure_ascii=False,indent=2),encoding="utf-8")
    for name in selected:
        started=datetime.now(timezone.utc).isoformat();print(f"Running {name} ...",flush=True)
        log=logs/f"{name}.log"
        with log.open("w",encoding="utf-8") as handle:
            done=subprocess.run(stages[name],cwd=ROOT,env=env,stdout=handle,stderr=subprocess.STDOUT)
        status.append({"stage":name,"started_utc":started,"finished_utc":datetime.now(timezone.utc).isoformat(),
            "state":"complete" if done.returncode==0 else "failed","exit_code":done.returncode,"log":str(log.relative_to(ROOT)),"command":stages[name]})
        latest[name]=status[-1]
        status_path.write_text(json.dumps(list(latest.values()),ensure_ascii=False,indent=2),encoding="utf-8")
        (runs/f"{run_id}.json").write_text(json.dumps(status,ensure_ascii=False,indent=2),encoding="utf-8")
        if done.returncode:
            print(f"FAILED {name}; see {log}",flush=True);raise SystemExit(done.returncode)
        print(f"Completed {name}",flush=True)
    print("Supported analyses completed. Coverage limitations: reports/method_coverage.tsv",flush=True)


if __name__=="__main__":main()
