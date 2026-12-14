"""Published orbital models for the auxiliary CORALIE and HARPS directions only."""
from co_overlap import *
from nv_roster import K,hz
NAMES=['HD1581','HD190248','HD115617','HD177565','HD39091']
TAPURL='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def shortlist():
    tab={z['target_name']:z for z in isolated()}
    return [tab[n]for n in NAMES]
def published():
    f=C/'known.csv.gz'
    if f.exists():return
    col=('hostname,tic_id,hd_name,hip_name,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_vmag,sy_gaiamag,'
          'st_mass,st_masserr1,st_rad,st_raderr1,st_teff,st_tefferr1,st_rotp,pl_name,pl_orbper,pl_orbpererr1,'
          'pl_tranmid,pl_orbtper,pl_orbeccen,pl_orblper,pl_bmasse,pl_bmasseerr1,pl_bmassprov,pl_rvamp,pl_rvamperr1,pl_rvamperr2,'
          'rv_flag,tran_flag,ttv_flag,sy_pnum,pl_refname,default_flag')
    cond=' OR '.join('(ra between %.7f and %.7f AND dec between %.7f and %.7f)'%(num(x['ra'])-.3,num(x['ra'])+.3,num(x['dec'])-.1,num(x['dec'])+.1)for x in shortlist())
    d,b=get(TAPURL,dict(query='SELECT '+col+' FROM ps WHERE '+cond,format='csv'),60)
    if d.get('status')!=200 or not b.startswith(b'hostname,tic_id,'):print(d.get('status'),d.get('error'),b[:60]);return
    f.write_bytes(gzip.compress(b,mtime=0));jwrite(C/'known.json',dict(d,extracted=dig(f)))
    print([(x['hostname'],x['pl_name'],x['pl_orbper'],x['tic_id'])for x in read(f)if x['default_flag']=='1'])
if __name__=='__main__':published()
