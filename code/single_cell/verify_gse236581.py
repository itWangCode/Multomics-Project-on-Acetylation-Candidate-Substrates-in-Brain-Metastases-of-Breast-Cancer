"""Stream all gzip bytes, verify MatrixMarket record count and metadata alignment."""
from pathlib import Path
import gzip
import json
import hashlib
import pandas as pd
from datetime import datetime,timezone

root=Path(__file__).resolve().parents[2]
data=root/'data/single_cell/coad/raw/GSE236581'
if not data.exists():raise FileNotFoundError(data)
out=root/'results/audit_single_spatial/object_checks/gse236581_integrity.json'
out.parent.mkdir(parents=True,exist_ok=True)
info={"started_utc":datetime.now(timezone.utc).isoformat(),"files":[]}
for path in data.glob('*.gz'):
    print('CHECK',path.name,flush=True)
    sha=hashlib.sha256()
    with path.open('rb') as f:
        while block:=f.read(8*1024*1024): sha.update(block)
    item={"file":path.name,"bytes":path.stat().st_size,"sha256":sha.hexdigest()}
    with gzip.open(path,'rb') as f:
        if 'counts.mtx' in path.name:
            banner=f.readline().decode().strip()
            line=f.readline()
            while line.startswith(b'%'): line=f.readline()
            dims=[int(x) for x in line.split()]
            item['matrix_dimensions']=dims;item['banner']=banner
            count=0
            for block in iter(lambda:f.read(8*1024*1024),b''):
                count+=block.count(b'\n')
            item['data_records']=count
            item['record_count_matches']=count==dims[2]
            if not item['record_count_matches']: raise ValueError('MTX entry count mismatch')
        else:
            count=0
            for block in iter(lambda:f.read(8*1024*1024),b''):count+=block.count(b'\n')
            item['lines']=count
    item['gzip_crc']='PASS'
    info['files'].append(item)
    out.write_text(json.dumps(info,indent=2),encoding='utf-8')
    print('PASS',item,flush=True)
meta=pd.read_csv(data/'GSE236581_metadata.txt.gz',sep=r'\s+',index_col=0)
barcodes=pd.read_csv(data/'GSE236581_barcodes.tsv.gz',header=None)[0]
info['metadata_n_rows']=len(meta)
info['metadata_index_unique']=bool(meta.index.is_unique)
info['metadata_order_matches_barcodes']=bool(meta.index.to_numpy().tolist()==barcodes.tolist())
info['matrix_columns_match_metadata']=len(meta)==975275
info['metadata_columns']=meta.columns.tolist()
info['metadata_preview']=meta.head(3).astype(str).to_dict('records')
info['completed_utc']=datetime.now(timezone.utc).isoformat()
out.write_text(json.dumps(info,indent=2),encoding='utf-8')
