"""Clock, stellar and aggregate row metadata. No archive dates."""
from xm_reg import *
from nv_roster import hz,K
STAR={
 'GJ 3512':['J/A+A/700/A242/tablea1','Gl 3512|LP 90-18|J08413+594'],
 'GJ 463':['J/A+A/700/A242/tablea3','Gl 463|Ross 690|J12230+640'],
 'GJ 9773':['J/A+A/700/A242/tablea4','Gl 9773|Wolf 1014|J22125+085'],
 'GJ 317':['J/A+A/700/A242/tablea2','Gl 317|LP 844-8|J08409-234'],
 'GJ 508.2':['J/A+A/700/A242/tablea5','Gl 508.2|BD+35 2439|J13209+342'],
 'TOI-1266':['J/AJ/169/109/fig2','PM J13119+6550|J13119+658'],
 'TOI-1759':['J/AJ/170/182/tablee1','TOI-1759 A|TYC 4266-736-1|J21474+627'],
 'TOI-1468':['J/A+A/666/A155/tableb3','LSPM J0106+1913|J01066+192'],
 'TOI-1685':['J/other/Sci/377.1211/toi1685r','PM J04343+4302|J04343+430'],
 'LHS 3154':['J/other/Sci/382.1031/tables1','J16063+408'],
 'Gliese 12':['J/AJ/170/335/tablea1','Gl 12|GJ 12|TOI-6251'],
 "Barnard's star":['J/AJ/162/61/table1','Gl 699|GJ699|J17578+046'],
 'TOI-521':['J/A+A/705/A260/toi521i',''],
 'TOI-2015':['J/AJ/168/93/table6','']}
def build():
    defaults=read('quiet/defaults.csv.gz')
    pubs=read('quiet/refs.csv.gz')
    cat=read(XM/'catalogs.csv')+read('north/viz.csv')
    stars=[]
    for name,(path,extra)in STAR.items():
        rows=[r for r in defaults if r['hostname']==name]
        if not rows:raise ValueError(name)
        refs=[k for k in pubs if k['hostname']==name]
        d=rows[0]
        n=int(next(v['n']for v in cat if v['path']==path))
        ids={x['gaia_dr3_id']for x in rows}
        if len(ids)!=1:raise ValueError('inconsistent ids')
        a={k:d[k]for k in ['hostname','ra','dec','sy_pmra','sy_pmdec','st_mass','st_rad','st_teff','st_rotp','sy_dist','hd_name','hip_name','sy_vmag','sy_gaiamag']}
        a.update(tic=d['tic_id'].split()[-1],source_id=d['gaia_dr3_id'].split()[-1],catalog=path,rows=n,aliases=extra)
        r,m,T=[num(a[k])for k in ['st_rad','st_mass','st_teff']]
        h=hz(r,m,T);p=(h[0]*h[3])**.5
        prev=[num(x['pl_rvamperr1'])for x in refs if num(x['pl_rvamperr1'])>0 and num(x['pl_rvamp'])>0]
        a.update(pin=h[0],pgh=h[1],pmg=h[2],pout=h[3],K3=K(3,p,m),K10=K(10,p,m),Kerr_best=min(prev,default=''),periods=' '.join(str(k)for k in sorted({num(x['pl_orbper'])for x in rows})))
        stars.append(a)
        print(name,n,np.round([h[0],h[3],a['K3'],a['K10']],2),a['Kerr_best'])
    write(XM/'stars.csv',stars)
    write(XM/'models.csv.gz',[x for x in refs_all() if x['hostname']in STAR])
def refs_all():return read('quiet/refs.csv.gz')+read('quiet/defaults.csv.gz')
if __name__=='__main__':
    if (XM/'time_lock.json').exists():raise RuntimeError('frozen')
    build()
