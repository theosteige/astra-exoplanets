"""Metadata-only processing on subjects of a prospective FFI test."""
from revisit_data import *
import public_records as pub
import whole_records,catalog_audit as ca,astro_bibliography as lit
from bs4 import BeautifulSoup
import csv,re
def planned_tce(x):
    # Isolate data from single-sector or wholly released discovery windows.
    # A multi-sector TCE spanning test data is not used to evaluate the forecast.
    k=set(map(int,x))
    t=pd.read_parquet(IDX/'events.parquet',columns=['tic','sectors','begin','end'],filters=[('tic','in',sorted(k))])
    tr=verify()[1]
    permitted=[];counts={i:0 for i in k}
    for r in t.itertuples(index=False):
        if set(range(int(r.begin),int(r.end)+1)).issubset(tr[r.tic]):
            permitted.append((int(r.tic),str(r.sectors)))
        else:counts[int(r.tic)]+=1
    d={i:[]for i in k}
    fields=['tceid','sectors','period','time0bt','duration','depth','num_transits','model_snr','dicco_msky','dicco_msky_err','ditco_msky','ditco_msky_err','table']
    for i,s in sorted(set(permitted)):
        z=pd.read_parquet(IDX/'events.parquet',columns=fields,filters=[('tic','==',i),('sectors','==',s)])
        d[i].extend(json.loads(z.to_json(orient='records',double_precision=14)))
    return d,counts

def records(group,tics):
    tics=list(map(int,tics))
    x=verify()[0].set_index('tic').loc[tics]
    folder='revisit_'+group;d=HERE.parent/'reports'/folder;d.mkdir(exist_ok=True,parents=True)
    assert not (d/'early.json').exists()
    eligible,masked=planned_tce(tics)
    results=[]
    def checked(p):
        b=gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes()
        meta=json.loads(p.with_suffix(p.suffix+'.meta').read_bytes())
        assert len(b)>0 and meta['sha256']==digest(b) and meta['status']==200,p
        return meta
    for i,r in x.iterrows():
        f=pub.R/str(i)
        rec={}
        for name in ['exofop.json','exofop.html.gz','ps.csv','toi.csv']:
            if not (f/name).exists():pub.lookup(i)
            rec[name]=checked(f/name)
        obj=json.loads((f/'exofop.json').read_bytes());basic=obj['basic_info']
        assert int(basic['tic_id'])==i
        names=basic['star_names'];ids=[str(i),str(r.source_id),str(r.name_2mass)]
        assert ids[1] in names or ids[2] in names,(i,names,ids)
        html=BeautifulSoup(gzip.decompress((f/'exofop.html.gz').read_bytes()),'html.parser')
        relevant=[s[:420]for s in html.stripped_strings if re.search(r'\b(?:[Cc]?TOI|CTOI|candidate|transit|eclips\w*|planet|tag|ephemer\w*|qualified|false positive)\b',s,re.I)]
        notes={n:v for n,v in obj.items()if re.search('note|tag|comment|planet_parameters|observing|tois|files|ctoi',n,re.I) and v}
        archive={n:list(csv.DictReader((f/(n+'.csv')).open()))for n in ['ps','toi']}
        results.append(dict(tic=int(i),aliases=names,terms=ids,receipts=rec,raw_fields=notes,
            html_keywords=relevant,archive=archive,tce=eligible[i],overlapping_or_other_runs=masked[i]))
        print(i,{k:len(v)for k,v in notes.items()},len(relevant),{k:len(v)for k,v in archive.items()},len(eligible[i]),masked[i],flush=True)
    terms={sid.encode():o['tic']for o in results for sid in o['terms']}
    ca.audit(terms,folder)
    whole_records.search(folder,[s.decode() for s in terms])
    lit.names=lambda:iter([(str(o['tic']),o['terms'])for o in results])
    lit.report(d/'literature_subset.json')
    save(d/'early.json',(json.dumps(dict(lock=LOCK,utc=pub.stamp(),rows=results),indent=1,allow_nan=False)+'\n').encode())
if __name__=='__main__':records(sys.argv[1],sys.argv[2:])

