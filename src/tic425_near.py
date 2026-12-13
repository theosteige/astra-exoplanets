"""Ephemeris matching on and off target. No manual filtering by name."""
from tic425_phot import *
import gaia
from httpdata import document
from urllib.parse import urlencode, quote
import io
RA=286.073115744;DEC=-32.354282196
LOC=Path('data/focused/425561347/cross');LOC.mkdir(exist_ok=True)
def viz(key,cat,r=45.):
    url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':cat,'-out.max':30000,'-c':'%.9f %.9f'%(RA,DEC),'-c.rm':r,'-out.add':'_r'})+'&-out.all'
    f=LOC/(key+'.tsv.gz')
    b=document(url,f,lambda b: b'#Column' in b,gz=True)
    a=pd.read_csv(io.BytesIO(b),sep='\t',comment='#',skip_blank_lines=True,dtype=str)
    a.columns=[s.strip()for s in a.columns]
    a=a.iloc[2:].reset_index(drop=True)
    for c in a:
        s=a[c].str.strip().replace('',np.nan)
        v=pd.to_numeric(s,errors='coerce')
        a[c]=v if v.notna().sum()==s.notna().sum()else s
    print(key,len(a),a.columns.tolist()[:24],flush=True)
    a.to_csv(LOC/(key+'.csv'),index=False)
    return a
def fields():
    for key,cat in [('VSX','B/vsx/vsx'),('TEB','J/ApJS/258/16'),('ASASSN','II/366/catalog')]:
        try:viz(key,cat)
        except Exception as e:print('failed',key,str(e)[:150],flush=True)
def gea():
    for key in ['vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates']:
        sql=f"""SELECT TOP 10000 a.*, b.ra,b.dec,b.phot_g_mean_mag FROM gaiadr4.{key} AS a INNER JOIN gaiadr4.gaia_source AS b ON
              a.source_id=b.source_id WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{RA},{DEC},0.75))"""
        try:
            a=gaia.query(' '.join(sql.split()),'wide425_'+key)
            print(key,len(a),a.columns.tolist()[:6],flush=True)
        except Exception as e:print('failed',key,str(e)[:124],flush=True)
def sep(ra,dec):
    dr,dd=np.deg2rad(ra-RA),np.deg2rad(dec-DEC)
    a=np.sin(.5*dd)**2+np.cos(np.deg2rad(dec))*np.cos(np.deg2rad(DEC))*np.sin(.5*dr)**2
    return 7200.*np.rad2deg(np.arcsin(np.sqrt(np.clip(a,0,1))))
def match(df,k):
    m=body(0)
    df=df.copy()
    df=df[np.isfinite(df.P)&(df.P>.02)].copy()
    df['ratio']=df.P/m.period
    r=df.ratio.to_numpy()
    relation=np.maximum(r,1/r)
    df['mult']=np.rint(relation).astype(int)
    df['displacement']=np.abs(relation-df.mult)/df.mult*2250.*24.
    obs=np.array([w.tc for w in allvis()])
    for name,dt in [('strict',1.),('wide',2.15)]:
        dif=np.abs(delta(obs[:,None],df.P.to_numpy(),df.E.to_numpy()))*24.
        df[name]=(dif<dt).sum(0)
    df['nearest']=np.nanmin(dif,axis=0)
    df['id']=df.id.astype(str)
    possible=(df.displacement<5.)&(df.mult<=12)
    close=df.r<2700.
    df['candidate']=possible&(df.wide>=3)
    df['catalog']=k
    v=df[(df.r<2700.)|possible|(df.wide>=6)&(df.mult<=8)].copy()
    v.to_csv(HOME/f'catalog_{k}.csv',index=False)
    print(k,'n',len(df),'field',int((df.r<2700).sum()),'period',possible.sum(),'ephem',df.candidate.sum(),'field period',sum(possible&close),flush=True)
    print(v[(v.candidate)|((v.r<2700.)&((v.wide>=4)&(v.P>2.)|v.displacement.lt(5)))].sort_values('r').head(6).reindex(columns='id P E r mult displacement wide'.split()).round(5).to_string(index=False),flush=True)
def tce():
    cat=pd.read_parquet('data/index/coordinates.parquet').drop_duplicates('tic')
    cat['r']=sep(cat.ra,cat.dec)
    extra=pd.concat([pd.read_csv(f,comment='#',usecols=['ticid','ra','dec'])for f in Path('ref').glob('raven*_table.csv.dat') if all(k in f.open().readline() for k in ['ra','dec','ticid'])],ignore_index=True).rename(columns={'ticid':'tic'})
    extra['r']=sep(extra.ra,extra.dec)
    cat=pd.concat([cat,extra]).drop_duplicates('tic')
    for k,df in [('TCE' ,pd.read_parquet('data/index/events.parquet',columns=['tic','tceid','period','time0bt','duration','depth','model_snr','begin','end']).rename(columns={'tceid':'id','period':'P','time0bt':'E'})),
        ('archive',pd.read_csv(R/'known.csv').rename(columns={'pl_name':'id','pl_orbper':'P','t0':'E'})),
        ('external',pd.read_csv(R/'external.csv').rename(columns={'source':'id','pl_orbper':'P','t0':'E'}))]:
        df=df.merge(cat[['tic','ra','dec','tmag','r']],on='tic',how='left')
        match(df,k)

def cross():
    from astropy.time import Time
    a=pd.read_csv('data/gaia/wide425_vari_eclipsing_binary.csv.gz')
    a['P']=1./a.frequency*(1-1.550519768e-8)
    a['r']=sep(a.ra,a.dec)
    a['E']=Time(2455197.5+a.reference_time.to_numpy()+a.geom_model_gaussian1_phase.fillna(0.).to_numpy()/a.frequency.to_numpy(),format='jd',scale='tcb').tdb.jd-2457000.
    a['id']=a.source_id
    match(a,'gaia')
    b=pd.read_csv(LOC/'VSX.csv')
    b['r']=sep(b.RAJ2000,b.DEJ2000)
    b['P']=pd.to_numeric(b.Period,errors='coerce')
    b['E']=pd.to_numeric(b.Epoch,errors='coerce')-2457000.
    b['id']=b.Name
    match(b,'vsx')
    for g in [a,b]:
        print(g[g.P>1.].assign(diff=abs(g.P-body(0).period)).nsmallest(2,'diff')[['id','r','P','E','diff']].round(5).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:globals()[arg]()
