"""Static catalogues, reciprocal guards, and propagated DR3 contrast census. No measurements."""
from ih_metadata import *
from uf_prior import report
from scipy.spatial.distance import cdist
def xy(ra,de,x=0,y=0,epoch=2016.,years=(2000.,2016.,2019.,2023.,2028.)):
    al=np.radians(ra);dl=np.radians(de);d=np.pi/(180*3.6e6)
    t=np.array(years)[:,None]-epoch
    a=al+d*t*np.nan_to_num(x)/np.cos(dl);b=dl+d*t*np.nan_to_num(y)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],-1)
def sep(a,b):
    return np.degrees(2*np.arcsin(.5*np.minimum(2,cdist(a,b))))*3600
def audit():
    static_guard()
    r=read(Y/'identity.csv');extra={}
    for v in r:
        k=v['tic'];v['tm']=v['name_2mass']
        d=json.loads((Y/'public'/k/'metadata.json').read_bytes())
        names=[s.strip()for s in d['names'].split(',')if not s.strip().startswith(('TIC ','Gaia ','2MASS '))]
        if not(v['tm']in d['names']and v['source_id']in d['names']):raise ValueError('alias')
        names+=['G264-012','G 264-12','G264-12']if k=='322391844'else[]
        if k=='12652442':names+=['471012250']
        for name in list(names):
            if name.startswith('GJ '):names+=[name.replace('GJ ',z)for z in('GJ','GL ','Gl ','Gliese ')]
            elif name.startswith(('LHS ','HIP ','UCAC4 ','WISE ')):names.append(name.replace(' ',''))
        extra[k]=sorted(set(names))
    output=Y/'claims.json'
    if not output.exists():jwrite(output,report(r,extra))
    data=json.loads(output.read_bytes());print('catalogues',len(data['sources']))
    for k,v in data['hits'].items():print(k,len(v),v[:12])
def supplement():
    static_guard()
    u=pd.read_csv(Y/'identity.csv');ra,dec,x,y=(u[k].values for k in ['ra16','dec16','pmra','pmdec'])
    p=xy(ra,dec,x,y)
    guard=[]
    for name,file in [('K2','../k2/tmp/relay/static.csv'),('Prime','../ttv/elongated/design.csv')]:
        a=pd.read_csv(file)
        if name=='K2':
            a=a[a.epic.isin([212744106,212817431])]
            if len(a)!=2:raise ValueError('K2')
            q=xy(a.ra00.values,a.dec00.values,a.pmra.values,a.pmdec.values,2000.)
        else:q=xy(a.ra.values,a.dec.values,epoch=2000.)
        m=np.min([sep(i,j)for i in p for j in q],axis=0);i,j=np.unravel_index(m.argmin(),m.shape)
        if m.min()<400:raise ValueError('separation')
        guard.append(dict(name=name,source=file,sha256=dig(Path(file)),n=len(a),nearest=str(int(a.iloc[j]['epic'if name=='K2'else'KIC'])),tic=int(u.tic.iloc[i]),min_arcsec=float(m[i,j])))
    jwrite(Y/'additional_guard.json',guard);print(guard)
    a=pd.read_csv(Y/'neighbors.csv.gz')
    years=[2018.,2021.,2024.,2028.]
    q=xy(a.ra.values,a.dec.values,a.pmra.values,a.pmdec.values,years=years)
    p=xy(ra,dec,x,y,years=years);m=np.min([sep(i,j)for i,j in zip(p,q)],axis=0)
    c=[]
    for i in range(len(u)):
        selfsel=(a.source_id==u.source_id.iloc[i]).values
        if selfsel.sum()!=1 or m[i,selfsel][0]>.5:raise ValueError('DR3')
        delta=a.phot_g_mean_mag.values-a.phot_g_mean_mag.values[selfsel][0]
        idx=np.where((m[i]<=90.)&~selfsel)[0]
        for j in idx:c.append(dict(tic=int(u.tic.iloc[i]),source_id=int(a.source_id.iloc[j]),min_arcsec=float(m[i,j]),dG=delta[j],apparent_eclipse_upper_ppm=1.e6/(1.+10**(.4*delta[j])),pm_missing=bool(pd.isna(a.pmra.iloc[j]))))
        print('DR3 neighbours G-band rough only',u.tic.iloc[i],len(idx),sorted((round(m[i,j],1),round(delta[j],2))for j in idx if delta[j]<8.)[:8])
    write(Y/'contrast.csv',sorted(c,key=lambda x:(x['tic'],x['min_arcsec'])))
if __name__=='__main__':supplement();audit()
