"""Local stellar-model sensitivity, not a posterior or exact planet radius.
Use 1 Earth-mass Kopparapu et al. 2014, ApJL 787 L29, Table 1, Eq. 4.
https://doi.org/10.1088/2041-8205/787/2/L29
"""
from geography import *
C=np.array([[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],
            [1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],
            [.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],
            [.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]])
def flux(rad,mass,teff,P,depth):
    r,m,t,p,d=map(float,[rad,mass,teff,P,depth])
    L=r*r*(t/5772.)**4;a=(m*(p/365.25)**2)**(1./3.);F=L/a**2
    recent,runaway,maximum,mars=C@((t-5780.)**np.arange(5))
    in_range=2600<=t<=7200
    return dict(R_star=r,M_star=m,teff=t,S_earth=F,a_AU=a,L_sun=L,matched_radius=r*np.sqrt(d)/.0091577,recent=recent,runaway=runaway,maximum=maximum,mars=mars,optimistic=bool(in_range and mars<=F<=recent),conservative=bool(in_range and maximum<=F<=runaway))
def estimates(r,tic,p,depth):
    base=Path('priority')/str(tic)
    out={'MK_sequence':flux(r.rad,r.mass,r.teff,p,depth)}
    if (base/'scan.json').exists():
        for k,v in enumerate(read(base/'scan.json').get('stellar',[])):
            if not all(v.get(x)for x in ['srad','mass','teff']):continue
            out[f'ExoFOP_{k}']=flux(v['srad'],v['mass'],v['teff'],p,depth)
    for f in [base/'dr4.json',base/'dr4_overview.json']:
        if not f.exists():continue
        obj=read(f)['target']
        if int(obj['source_id'])==int(r.source_id)and obj.get('teff'):out['DR4_Teff_MK_scale']=flux(r.rad,r.mass,obj['teff'],p,depth)
        break
    return out
def inspect():
    t=pd.read_csv('roster.csv').set_index('survey_id')
    d=pd.read_csv('summary.csv.gz')
    v=d[(d.sign==1)&(d['flags']=='-')&(d.rp<=2.5)&(d.period>=d.pv)&(d.period<=d.pe)].drop_duplicates('source_id')
    for idx,a in v.iterrows():
        tic=int(a.tic);base=Path('priority')/str(tic)
        if not(base/'scan.json').exists():continue
        r=t.loc[a.survey_id]
        o=estimates(r,tic,a.period,a.depth)
        print(int(a.survey_id),tic,'S',[(k,round(x['S_earth'],2),round(x['matched_radius'],2),x['optimistic'],x['conservative'])for k,x in o.items()])
if __name__=='__main__':inspect()
