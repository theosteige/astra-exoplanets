"""Independent catalog matches, no observation products."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from fill_power import ROOT,read,emit
import host_cones as cones


def query(online=False):
    f=read(ROOT/'static.csv')
    f['ra']=f.ra16;f['dec']=f.dec16
    cones.OUT=ROOT/'gaia'
    g=cones.CATALOGS['g4']
    cones.CATALOGS['g3']=(g[0],'gaiadr3.gaia_source',g[2].replace(',teff',''))
    cones.CATALOGS['m2']=(cones.CATALOGS['w2'][0],'fp_psc','designation,ra,dec,j_m,j_cmsig,h_m,h_cmsig,k_m,k_cmsig,ph_qual,cc_flg,rd_flg,bl_flg')
    answer={}
    for tag in ('g3','w2','m2'):
        try:
            if tag=='g3':
                cat=cones.get(tag,f,0,online)
            else:
                cat=pd.concat([cones.get(tag,f.iloc[i:i+1],i,online)for i in range(len(f))],ignore_index=True)
        except Exception as err:
            print(tag,type(err).__name__,str(err)[:320],flush=True)
            continue
        print(tag,len(cat),cat.epic.nunique(),flush=True)
        answer[tag]=cat
    if len(answer)!=3:return
    rows=[]
    for r in f.itertuples():
        row=dict(epic=r.epic,tid=r.tid,gaia2=r.Gaia,gaia4=r.source_id)
        for key,epoch,mag in [('g3',2016.,'phot_g_mean_mag'),('w2',2010.5,'w1mpro'),('m2',2000.,'k_m')]:
            q=answer[key]
            a=q[q.epic==r.epic].copy()
            u,v=[(epoch-2016.)*vel/1000. for vel in (r.pmra,r.pmdec)]
            a['sep']=np.hypot((a.ra-r.ra16)*3600.*np.cos(np.deg2rad(r.dec16))-u,(a.dec-r.dec16)*3600.-v)
            a=a.sort_values('sep')
            if not len(a):continue
            m=a.iloc[0]
            extra=a.iloc[1:].copy()
            extra['dm']=extra[mag]-m[mag]
            close=extra[extra.sep<24.]
            row[key+'_sep']=m.sep
            row[key+'_second']=extra.sep.min()
            row[key+'_dmag24']=close.dm.min()
            row[key+'_flux24']=np.sum(10.**(-.4*close.dm))
            if key=='g3':
                row.update(dr3=m.source_id,g3_ruwe=m.ruwe,g3_ipd=m.ipd_frac_multi_peak,
                     g3_G=m.phot_g_mean_mag,g3_plx=m.parallax,g3_error=m.parallax_error,
                     verify3=bool(m.sep<1. and abs(m.phot_g_mean_mag-r.G)<.5))
            elif key=='w2':
                row.update(ALLWISE=m.designation,W1=m.w1mpro,W2=m.w2mpro,w2_flags=m.cc_flags,w2_grade=m.ph_qual,w2_ext=m.ext_flg)
            elif key=='m2':
                row.update(TWOMASS=m.designation,J=m.j_m,H=m.h_m,K=m.k_m,Kerr=m.k_cmsig,m2_flags=m.cc_flg,m2_grade=m.ph_qual,
                    m2_blend=m.bl_flg,verify2=bool(m.sep<1.5 and m.designation==r.tm_name.split('J')[-1]))
        rows.append(row)
    x=pd.DataFrame(rows)
    emit(ROOT/'field_checks.csv',x)
    print(x[['epic','dr3','g3_ruwe','g3_sep','w2_sep','m2_sep','W1','W2','g3_dmag24','w2_dmag24','m2_dmag24','verify3','verify2']].round(3).to_string(index=False))


if __name__=='__main__':query('--online'in sys.argv)
