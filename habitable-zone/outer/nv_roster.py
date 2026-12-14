"""Form the prospective catalogue-time inventory. No calls to observational tables."""
from nv_base import *
# Only references to the intended star and specific instruments. Time offsets are catalogue definitions.
SELECTION=[
('LHS 1903','J/other/Sci/392.L2348/harpn-rv','HARPS-N','BJD',0),
('TOI-6255','J/AJ/168/101/hrspec','KPF+CARMENES','BJD',0),
('TOI-4438','J/A+A/713/A166/tablec1','SPIRou','JD',2400000),
('TOI-1452','J/AJ/164/96/tabled1','SPIRou+IRD','BJD',0),
('TOI-521','J/A+A/705/A260/toi521i','IRD','BJD',0),
('TOI-1634','J/other/Sci/377.1211/toi1634r','multiple','BJD',0),
('TOI-1695','J/AJ/165/167/fig5','HARPS-N','BJD',0),
('TOI-1453','J/A+A/696/A86/tablea2','HARPS-N','BJD',2400000),
('TOI-1416','J/A+A/677/A12/allrv','multiple','BJD',0),
('TOI-1416','J/A+A/677/A12/hn','HARPS-N','BJD',0),
('TOI-2443','J/A+A/693/A7/tablea1','HARPS-N','BJD',2457000),
('Ross 176','J/A+A/700/A216/rv','CARMENES','BJD',0),
('HD 235088','J/A+A/693/A32/tablea1','HARPS-N','BJD',2457000),
('TOI-1807','J/A+A/664/A163/tablee1','HARPS-N','JD',2450000),
('TOI-1807','J/A+A/664/A163/tablee2','HARPS-N','JD',2450000)]
def hz(rad,mass,teff):
    c=[[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],[1.107,1.332e-4,1.580e-8,-8.308e-12,-1.931e-15],
       [.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],[.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]]
    f=np.array([np.polynomial.polynomial.polyval(teff-5780.,a)for a in c])
    return 365.2568983*(rad**2*(teff/5772.)**4/f)**.75*mass**-.5
def K(m,p,mass):return .08946*m*(p/365.2568983)**(-1/3)*mass**(-2/3)
def run():
    if (D/'time_lock.json').is_file():raise FileExistsError
    tables={(r['host'],r['path']):r for r in read(D/'viz.csv')}
    fields={q['path']:q['fields']for q in map(json.loads,(D/'schema.jsonl').read_text().splitlines())if q['fields']}
    hosts={r['hostname']:r for r in read(D/'guard_priority.csv')}
    claims={k:r for base in (D,D/'more')for k,r in json.loads((base/'claims.json').read_bytes()).items()}
    planets=[r for base in (D,D/'more')for r in read(base/'planets.csv.gz')if r['default_flag']=='1']
    deny=json.loads((D/'exclusions.json').read_bytes())
    chosen=[];ctrl=[]
    for i,(k,path,fac,stamp,off)in enumerate(SELECTION):
        h=hosts[k];m=num(h['st_mass']);t=num(h['st_teff']);r=num(h['st_rad'])
        pin,pgh,pmax,pout=hz(r,m,t)
        assert k!=deny['target']and h['tic_id'].split()[-1]!=deny['tic']and not h['search'] and not h['k2']
        if h['bank']:
            assert (h['bank'],fac)in (('historyT20','HARPS-N'),('neonDR1','SPIRou+IRD'))
        a=tables[k,path];q=[x['field']for x in fields[path]];assert 'recno'in q and stamp in q
        cols=','.join(['recno',stamp]+(['Inst']if 'Inst'in q else []))
        stars=claims[k];assert stars['tic']==h['tic_id'].split()[-1]
        row=dict(id='v%02d'%i,host=k,tic=stars['tic'],ra=h['ra'],dec=h['dec'],code=a['code'],path=path,facility=fac,expected=a['n'],
              fields=cols,offset=off,stamp=stamp,mass=m,radius=r,teff=t,pin=pin,pgh=pgh,pmax=pmax,pout=pout,
              K3_in=K(3,pin,m),K3_outer=K(3,pout,m),K10_mid=K(10,(pin*pout)**.5,m),prior_bank=h['bank'],prior_inventory=h['inventory'])
        chosen.append(row)
        if k in {x['host']for x in ctrl}:continue
        for x in planets:
            if x['hostname']!=k:continue
            ctrl.append(dict(host=k,planet=x['pl_name'],P=x['pl_orbper'],Perror=x['pl_orbpererr1'],epoch=x['pl_tranmid'],epoch_error=x['pl_tranmiderr1'],rvamp=x['pl_rvamp'],error=x['pl_rvamperr1'],transit=x['tran_flag'],rotation=x['st_rotp'],
                        fop=' '.join(str(y['per'])for y in stars['planet_parameters'])))
        print(k,round(pin,2),round(pout,2),round(row['K10_mid'],2),flush=True)
    write(D/'tables.csv',chosen);write(D/'controls.csv',ctrl)
    print('hosts',len({x['host']for x in chosen}),len(chosen),'candidate tables',sum(int(x['expected'])for x in chosen),'tabular rows before duplicate checks')
if __name__=='__main__':run()
