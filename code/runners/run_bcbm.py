"""Run from any working directory without installing the local package."""
from pathlib import Path
import os
import sys
root=Path(__file__).resolve().parents[2]
# Avoid large implicit BLAS thread pools for tiny patient-level matrices.
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(key,"1")
sys.path.insert(0,str(root/"code"/"methodology"/"src"))
from acetylomics.pipeline import run
if __name__=="__main__":
    run(sys.argv[1] if len(sys.argv)>1 else root/"configs"/"bcbm.json")
