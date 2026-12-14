"""Motion-propagated supplementary TESS exclusions for the UCD imaging feasibility study."""
from uf_model import *
DATES=np.array([2000.,2008.,2014.,2016.,2018.,2020.,2022.,2024.,2026.,2027.,2028.])
def positions(tab):
    def numeric(k):
        return pd.to_numeric(tab[k],errors='coerce').astype(float).values if k in tab else np.full(len(tab),np.nan)
    a,z=[np.where(np.isfinite(numeric(k+'16')),numeric(k+'16'),numeric(k))for k in ('ra','dec')]
    if not np.all(np.isfinite(a+z)):raise ValueError('position')
    u,w=[np.nan_to_num(numeric(q))/3.6e6 for q in ('pmra','pmdec')]
    c=(DATES[:,None]-2016.)
    r=np.radians(a+c*u/np.cos(np.radians(z)));b=np.radians(z+c*w)
    return np.stack([np.cos(r)*np.cos(b),np.sin(r)*np.cos(b),np.sin(b)],axis=-1).reshape(-1,3)
def run():
    if (Q/'allocation.json').exists():raise ValueError('sealed')
    entries=pd.read_csv(Q/'model.csv.gz',dtype='str');xyz=positions(entries);allrows=[];m=len(entries)
    paths=['../astra-exoplanets/habitable-zone/frontier/stars.csv.gz','../ttv/gap/proposal.csv','../ttv/ngts/mirror/all_guard.csv','trappists/fresh.csv','trappists/stars.csv','../k2/design/imaged/sample.csv','../k2/design/drift/sample.csv','../ttv/opal/metadata.csv']
    tags=entries.source_id.to_numpy()
    smallest=np.full(m,np.inf);mismatched=np.zeros(m,dtype=bool)
    for key in paths:
        f=Path(key);t=pd.read_csv(f,usecols=lambda k:k in ('source_id','Gaia','GaiaDR3','tier','ra','ra16','dec','dec16','pmra','pmdec'),dtype='str')
        if 'tier'in t:t=t[t.tier!='check']
        conflicts=set().union(*(set(t[k])for k in t if k in ('source_id','Gaia','GaiaDR3')))
        exact=np.isin(tags,list(conflicts));mismatched|=exact
        pos=positions(t)
        sep=cKDTree(pos).query(xyz)[0].reshape(len(DATES),m).min(axis=0)*206264.8063
        smallest=np.minimum(smallest,sep)
        row=dict(source=key,n=len(t),sha=dig(f),epoch_pairs=len(DATES)**2,nearest=round(min(sep),5),top50=round(min(sep[:50]),5),near310=int(np.sum(sep<310)),near400=int(np.sum(sep<400)),exact=int(sum(exact)))
        print(key,row['n'],row['nearest'],row['top50'],row['near310'],row['near400'],row['exact'])
        allrows.append(row)
    write(Q/'guard.csv',allrows)
    entries['min_sep']=smallest;entries['matched']=mismatched
    u=entries[(entries.min_sep>400)&~entries.matched].head(64)
    write(Q/'provisional.csv',u.to_dict('records'))
if __name__=='__main__':run()
