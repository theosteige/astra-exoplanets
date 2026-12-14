"""Conservative exact-identifier screen before numerical scoring.
A text hit calls for manual review and does not prove an astronomical report.
"""
from geography import *
import re,zipfile,gzip,io
M=Path('metadata')
def get():
    roots=sorted(Path('../refs').glob('*.md'))+sorted(Path('../refs').glob('*_tree.txt'))
    roots+=sorted((F/'repository').glob('*records.zip'))+[OLD/'ref/prior_scan/h24033274_exoplanets_zenodo.zip']
    ids=set();gids=set();aliases=set();hist={};exclusions=set()
    def check(b):
        ids.update(int(a) for a in re.findall(rb'(?i)(?:^|[^a-z])(?:tic(?:_id|id)?[\s\-:#_,"\x27/]*|candidates/)([0-9]{4,12})(?![0-9])',b))
        gids.update(int(a)for a in re.findall(rb'(?<![0-9])[0-9]{17,19}(?![0-9])',b))
        aliases.update(x.decode()for x in re.findall(rb'[0-9]{8}[+-][0-9]{7}',b))
    def record(f,n):
        hist[str(f)]=dict(sha256=sha(f),rows_or_members=n)
    for f in roots:
        if str(f).endswith('.zip'):
            if f.parent==F/'repository':assert sha(f)==read(f.with_suffix('.meta.json'))['sha256']
            with zipfile.ZipFile(f)as z:
                names=[n for n in z.namelist()if n.lower().endswith(('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsx','.tex','.jsonl','.rst','.dat','.table','.tbl'))]
                for k in names:check(k.encode()+b'\n'+z.read(k))
                record(f,len(names))
        else:check(f.read_bytes());record(f,1)
        print(f.name,len(ids),len(gids),len(aliases),flush=True)
    for f in roots:
        if f.name.endswith('_tree.txt'):ids.update(int(x)for x in re.findall(r'(?<![0-9])([0-9]{6,12})(?![0-9])',f.read_text()))
    for nm in ['candidate','tce']:
        f=Path('../refs/lastovka')/(nm+'_table.txt')
        found=[int(line[:10])for line in f.read_text().splitlines()if line[:10].strip().isdigit()]
        assert len(found)==(181 if nm=='candidate'else 1376)
        ids.update(found);record(f,len(found))
    for f,k in [(OLD/'ref/nasa_toi.dat','tid'),(OLD/'ref/exo_ctoi.dat','TIC ID'),(OLD/'ref/inversion_readout_real_new_2026-11.csv','tic_id')]+[(OLD/'results'/f'{nm}.csv','tic')for nm in ['known','external','search_cohorts']]+[(x,'TIC')for x in (OLD/'ref').glob('eumemic*.csv')]:
        found=pd.read_csv(f,usecols=[k])[k].dropna().to_numpy(dtype='int64')
        ids.update(found.tolist());record(f,len(found))
    q=OLD/'data/index/coordinates.parquet'
    exclusions.update(pd.read_parquet(q,columns=['tic']).tic.dropna().to_numpy(dtype='int64').tolist());record(q,len(exclusions))
    s=pd.read_csv('roster.csv',dtype={'name_2mass':'string'})
    hit=s[s.source_id.isin(gids)|s.name_2mass.isin(aliases)]
    hit[['survey_id','source_id','name_2mass']].to_csv(M/'prior_metadata_hits.csv',index=False)
    print('TIC flags',len(ids),'2-min',len(exclusions),'Gaia/2MASS flags',len(hit))
    p=M/'prior_mask.npz'
    np.savez_compressed(p,known=np.array(sorted(ids),dtype='i8'),two=np.array(sorted(exclusions),dtype='i8'),stars=hit.source_id.to_numpy(dtype='i8'))
    (M/'prior_mask.json').write_text(json.dumps(dict(created=utc(),sha256=sha(p),inputs=hist),indent=1)+'\n')
def load_masks():
    p=M/'prior_mask.npz'
    assert sha(p)==read(M/'prior_mask.json')['sha256']
    with np.load(p)as h:
        return {k:set(v.tolist())for k,v in h.items()}
if __name__=='__main__':get()
