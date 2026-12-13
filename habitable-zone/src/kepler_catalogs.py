"""Retrieve public metadata for a target-selected Kepler search."""
import csv,io,requests,sys,hashlib,json,time,datetime,gzip
from urllib.parse import urlencode
from pathlib import Path
from public_records import fetch
META=Path('refs/kepler')
TOP=Path(__file__).resolve().parents[1]
LAB=TOP/'kepler'
def hashf(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tap(table,cols,cut=''):
    return 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query='select '+cols+' from '+table+(' where '+cut if cut else ''),format='csv'))
def targets():
    return {'input.tsv.gz':{'-source':'J/AJ/159/280/table1','-out':'KIC,gmag,Ksmag,plx,e_plx,RUWE,Ncomp,_RA,_DE','-out.max':'250000'},
    'output.tsv.gz':{'-source':'J/AJ/159/280/table2','-out':'KIC,Mass,E_Mass,e_Mass,Teff,E_Teff,e_Teff,Rad,E_Rad,e_Rad,Lum,E_Lum,e_Lum,GOF,Dist','-out.max':'100000','Teff':'<5000','Rad':'<0.9'},
    'ks.csv.gz':tap('q1_q17_dr25_ks','kepid,ra,dec,kepmag,teff,radius,mass,rrmscdpp01p5,rrmscdpp03p0,rrmscdpp06p0,rrmscdpp12p0,dutycycle,dataspan,st_quarters,tm_designation',"kepmag<18.8"),
    'tce.csv.gz':tap('q1_q17_dr25_tce','kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth,tce_prad,tce_max_mult_ev,tce_model_snr'),
    'koi.csv.gz':tap('cumulative','kepid,kepoi_name,kepler_name,koi_disposition,koi_period,koi_time0bk,koi_duration,koi_depth,koi_prad,koi_insol,koi_model_snr,koi_srad'),
    'ps.csv.gz':tap('ps','pl_name,hostname,ra,dec,tic_id,gaia_dr3_id,pl_orbper,pl_tranmid,pl_trandur,pl_rade,pl_insol','default_flag=1')}
def retrieve(keys):
    META.mkdir(parents=True,exist_ok=True)
    for k,v in targets().items():
        if keys and k.split('.')[0]not in keys:continue
        url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode(v) if isinstance(v,dict)else v
        b=fetch(META/k,url,allow=80000000)
        if not b:continue
        print(k,len(b),b.count(b'\n'),[ln[:180]for ln in b.splitlines()if ln and not ln.startswith(b'#')][:1],flush=True)
if __name__=='__main__':retrieve(sys.argv[1:])
