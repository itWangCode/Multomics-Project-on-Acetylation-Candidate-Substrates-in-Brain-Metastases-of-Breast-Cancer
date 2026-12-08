from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/"code/methodology/src"))
from acetylomics.spatial import run
if __name__=="__main__":run(root, data_relative="data/spatial/bcbm/GSE179572", substrate_relative="data/references/derived/substrates_110.csv")
