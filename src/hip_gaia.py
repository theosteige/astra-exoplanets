"""Check Gaia non-single-star, transit and variability tables for all Gaia DR4 sources in the target cone."""
from gaia import *
def check():
    cone=pd.read_csv(G/'dr4_164767175_125.csv.gz',dtype={'source_id':'str'})
    ids=','.join(cone.source_id.to_list())
    rows=[]
    for path in sorted(G.glob('cols_*.csv.gz')):
        n=path.name[5:-7]
        cols=pd.read_csv(path)
        if not 'source_id' in cols.column_name.to_list():continue
        try:
            q=query('SELECT TOP 1000 * FROM gaiadr4.'+n+' WHERE source_id IN ('+ids+')','hip_'+n)
            rows.append(dict(table=n,field=len(cone),count=len(q),target=int((q.source_id.astype(str)==cone.source_id.iloc[0]).sum())))
            print(rows[-1],flush=True)
        except Exception as e:print(n,str(e)[:120])
    pd.DataFrame(rows).to_csv('results/hip8152/gaia_checks.csv',index=False)
if __name__=='__main__':check()
