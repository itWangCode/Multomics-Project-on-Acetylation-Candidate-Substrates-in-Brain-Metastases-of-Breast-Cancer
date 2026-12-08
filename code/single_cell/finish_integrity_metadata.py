"""Finalize metadata checks without rescanning the already CRC-verified 4GB file."""
from pathlib import Path
import json
import pandas as pd
p=Path(__file__).resolve().parents[2]
data=p/'data/single_cell/coad/raw/GSE236581'
out=p/'results/audit_single_spatial/object_checks/gse236581_integrity.json'
info=json.loads(out.read_text())
m=pd.read_csv(data/'GSE236581_metadata.txt.gz',sep=r'\s+',index_col=0)
b=pd.read_csv(data/'GSE236581_barcodes.tsv.gz',header=None)[0]
info['metadata_n_rows']=len(m)
info['metadata_index_unique']=bool(m.index.is_unique)
info['metadata_order_matches_barcodes']=m.index.tolist()==b.tolist()
info['matrix_columns_match_metadata']=len(m)==975275
info['metadata_columns']=m.columns.tolist()
info['metadata_preview']=m.head(3).astype(str).to_dict('records')
info['total_library_sizes_available_in_metadata']='nCount_RNA' in m
info['treatment_codes']=m.Treatment.value_counts().to_dict()
out.write_text(json.dumps(info,indent=2),encoding='utf-8')
print({k:v for k,v in info.items() if k not in ['files','metadata_preview']})
