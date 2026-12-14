"""Static literature solutions for a precision RV census, including non-transiting nearby hosts."""
from nv_viz import *
Q=Path('quiet')
def run():
    cols=('hostname,tic_id,hd_name,hip_name,gaia_dr3_id,ra,dec,sy_pmra,sy_pmdec,sy_dist,sy_vmag,sy_gaiamag,'
          'st_mass,st_masserr1,st_rad,st_raderr1,st_teff,st_tefferr1,st_rotp,pl_name,pl_orbper,pl_orbpererr1,'
          'pl_tranmid,pl_orbtper,pl_orbeccen,pl_orblper,pl_bmasse,pl_bmasseerr1,pl_bmassprov,pl_rvamp,pl_rvamperr1,pl_rvamperr2,'
          'rv_flag,tran_flag,ttv_flag,sy_pnum,pl_refname,default_flag')
    opts={'refs':'rv_flag=1 AND pl_rvamp IS NOT NULL AND sy_dist<100 AND (st_teff<=5200 OR st_mass<=0.85)', 
          'defaults':'default_flag=1 AND sy_dist<100 AND (st_teff<=5200 OR st_mass<=0.85)'}
    for key,where in opts.items():
        f=Q/(key+'.csv.gz')
        if f.is_file():continue
        d,b=get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',{'query':'SELECT '+cols+' FROM ps WHERE '+where,'format':'csv'},60)
        print(key,d.get('status'),len(b),b[:90],flush=True)
        if b.startswith(b'hostname,tic_id,'):f.write_bytes(gzip.compress(b,mtime=0))
        jwrite(Q/(key+'.json'),d)
if __name__=='__main__':run()
