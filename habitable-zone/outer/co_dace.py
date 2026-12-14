"""Audit prior DACE releases by instrument and public target identifier. No time or velocity columns."""
from co_query import *
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
import pyarrow as pa
def projection(f):
    fields=['instrument_name','target_catname']
    if f.suffix=='.parquet':
        return pq.read_table(f,columns=fields,use_threads=False).to_pylist()
    return pacsv.read_csv(f,read_options=pacsv.ReadOptions(use_threads=False),
        convert_options=pacsv.ConvertOptions(include_columns=fields,column_types={x:pa.string()for x in fields})).to_pylist()
def run():
    root=H/'data/rv/followup/dace'
    runs=[('previous',sorted(root.glob('*.csv.gz'))),('previous-focused',sorted((H/'data/focused').glob('*/*_dace.csv.gz'))),
        ('previous-HIP8152',[H/'ref/dace_hip8152.csv']),('neon-DACE',sorted(Path('../rv_neon/data/holdout_dace').glob('*.parquet'))),
        ('neon-filtered',sorted(Path('../rv_neon/data/holdout_espresso').glob('*.parquet')))]
    counts=[];origin=[]
    for bank,files in runs:
        total=Counter()
        for f in files:
            z=projection(f);ids=Counter((str(x['instrument_name']or ''),str(x['target_catname']or ''))for x in z)
            for a,b in sorted(ids):
                count=ids[a,b]
                total[a]+=count
                origin.append(dict(bank=bank,filename=f.name,instrument=a,target=b,n=count))
        print(bank,len(files),sum(total.values()),[(k,v)for k,v in total.items()if 'CORA'in k.upper()],flush=True)
        for k,n in sorted(total.items()):counts.append(dict(bank=bank,files=len(files),instrument=k,n=n))
    write(C/'dace_index.csv.gz',origin);write(C/'dace_counts.csv',counts)
if __name__=='__main__':run()
