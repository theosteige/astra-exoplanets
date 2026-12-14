"""Derive the search manifest from frozen public metadata and prior receipts."""
import pandas as pd
from acquire import D,product,sha
from singlefold_catalog import DEST,CONTROL,SURVEYS,write


def main():
    data=pd.read_csv(DEST/'potential.csv',dtype={'Gaia':str,'tic_gaia':str})
    checks=pd.read_csv(DEST/'overlaps.csv')
    old=pd.read_csv(D/'sample.csv',usecols=['epic','snr1']).rename(columns={'snr1':'initial_snr1'})
    m=data.merge(checks,validate='one_to_one',on='epic').merge(old,validate='one_to_one',on='epic')
    assert len(m)==997
    ok=(~m.k2_excluded)&(~m.external_overlap)&m['flags'].isna()&m.public_index.isna()&(~m.known)
    ok&=(m.Gaia==m.tic_gaia)&(m.prv<=25)&(m.r<.60)&(m.snr1>=2.50)
    fields=list(data)+['initial_snr1','K2_spent_or_reserved_arcsec','pair_arcsec','k2_excluded','external_overlap']
    science=m.loc[ok,fields].copy()
    science['role']='discovery';science['later']='reserved'
    controls=m.loc[m.epic.isin(CONTROL),fields].copy()
    controls['role']='positive_control';controls['later']='forbidden'
    for group in (science,controls):group['external_use']='forbidden'
    assert len(science)==640 and len(controls)==3 and set(controls.epic)==CONTROL
    assert science.epic.is_unique and science.tid.is_unique and science.Gaia.is_unique
    assert not set(science.epic)&set(pd.read_csv(DEST/'reservations.csv').epic)
    assert not set(science.epic)&{220166618,211410771,211423671,211908826,211934092,211718187}
    assert 248342667 not in set(science.tid)
    assert min(science.K2_spent_or_reserved_arcsec.min(),science.pair_arcsec.min())>=105.
    sff={(r.epic,r.code):r for r in pd.read_csv(D/'inputs.csv').itertuples()}
    fcor={(source,r.epic,r.camp):r for source in SURVEYS for r in pd.read_csv(D/source/'receipts.csv').itertuples()}
    rows=[]
    for r in pd.concat([science,controls]).itertuples():
        e,c=r.epic,r.train
        assert (c,r.test)in ((5,16),(5,18),(6,17))
        a=fcor[r.source,e,c];b=sff[e,c]
        assert a.status=='available' and b.rows_withheld==0 and len(a.sha256)==len(b.sha256)==64
        rows.append(dict(epic=e,campaign=c,role=r.role,source=r.source,FCOR=a.sha256,SFF=b.sha256,
                         FCOR_prefix=a.url,SFF_text='https://archive.stsci.edu/hlsps/'+product(e,c)))
    products=pd.DataFrame(rows)
    assert products.FCOR.is_unique and products.SFF.is_unique
    for key,table in [('sample',science),('controls',controls),('products',products)]:
        write(key,table)
        print(key,len(table),sha((DEST/(key+'.csv')).read_bytes()))
    print(science.groupby(['train','test']).size())
    print('Nearest later and peer',science.K2_spent_or_reserved_arcsec.min(),science.pair_arcsec.min())


if __name__=='__main__':main()
