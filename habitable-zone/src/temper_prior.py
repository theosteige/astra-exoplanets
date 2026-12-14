"""Early prior-art triage only. Never download attachments or reserved light curves."""
import kepler_advance as a
import astro_bibliography as ar
from temper_discovery import *
from concurrent.futures import ThreadPoolExecutor
import catalog_audit as ca
def triage(t,sign=1):
    return t.query('~control & ~possible_tce & sign==@sign & expected_events>0 & p_drop>=4.1 & q_z>=4.55 & s_z>=5. & p_rms<1.45 & p_chi<2.6 & P>prv & P<pem & rating>=5.8 & expected_z>3.5 & opp<7.8 & dr>.42 & dr<1.35').sort_values('rating',ascending=False).drop_duplicates('KIC')
def metadata(name,x):
    d=C/name;d.mkdir(parents=True,exist_ok=True)
    assert not (d/'prospective.json').exists()
    s=d/'selection.csv'
    if not s.exists():x.to_csv(s,index=False,float_format='%.13g')
    else:assert x.KIC.tolist()==pd.read_csv(s).KIC.tolist()
    with ThreadPoolExecutor(2)as pool:ident=list(pool.map(a.lookup_kic,x.itertuples(index=False)))
    identpath=d/'identities.json'
    identpath.write_text(json.dumps(ident,indent=2)+'\n')
    terms=ca.query([m['tic']for m in ident if 'tic'in m])
    subs=[]
    for r,o in zip(x.itertuples(index=False),ident,strict=True):
        k=r.KIC;tic=o.get('tic',k)
        vals=[str(k),str(tic),'KIC '+str(k),'kplr'+str(k).zfill(9),str(r.tm_designation).replace('2MASS J',''),str(o.get('nearest',{}).get('GAIA',''))]
        for term in vals:
            if len(term)>=7:terms[term.encode()]=tic
        subs.append((str(k),sorted(set(v for v in vals if ar.PAT.fullmatch(v)))))
        print(k,tic,o.get('error'),o.get('planet_rows'),len(o.get('files',[])),flush=True)
    ar.names=lambda:iter(subs)
    ar.report(d/'literature_subset.json')
    ca.audit(terms,'temper_'+name)
if __name__=='__main__':
    t=pd.read_csv(sys.argv[2])
    if len(sys.argv)>3:
        x=t[t.KIC.isin(list(map(int,sys.argv[3:])))&(t.sign==1)].drop_duplicates('KIC')
    else:x=triage(t)
    print(len(x),x.KIC.tolist(),flush=True)
    if len(x):metadata(sys.argv[1],x)

