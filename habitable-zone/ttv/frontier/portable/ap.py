"""Post-allocation comparison with DR4 stellar estimates. No epoch tables."""
from color_catalog import *
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
def query():
 folder=Z/'ap';folder.mkdir(exist_ok=True);metadata.P=folder
 a=pd.read_csv(Z/'roster.csv',dtype={'dr4':str})
 rows=[];base=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 fields='source_id,'+','.join(v+suffix for v in base for suffix in ('','_lower','_upper'))
 for j in range(0,len(a),50):
  ids=a.dr4.iloc[j:j+50]
  sql=f"SELECT {fields} FROM gaiadr4.ap_xp WHERE source_id IN ("+','.join(ids)+')'
  b=fetch(str(j)+'.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
  if not b or b.lstrip().startswith(b'<'):continue
  d=pd.read_csv(io.BytesIO(b),dtype={'source_id':str})
  assert set(d.source_id)<=set(ids)
  rows.append(d)
 if not rows:return
 d=pd.concat(rows,ignore_index=True)
 m=a.merge(d,left_on='dr4',right_on='source_id',how='left',validate='1:1')
 for key,t,r,mass,l in [('gsp','teff_gspphot','radius_gspphot','mass_gspphot',None),('flame','teff_gspphot','radius_flame','mass_flame','lum_flame'),('berger','Teff','Rad','Mass',None),('MK','Teff4','Rk','Mk',None)]:
  lumi=m[l]if l else m[r]**2*(m[t]/5772.)**4
  m[key+'_rv'],m[key+'_rg'],m[key+'_mg'],m[key+'_em']=hz(m[t],lumi,m[mass])
 m.to_csv(folder/'models.csv.gz',index=False,compression={'method':'gzip','mtime':0})
 print('Coverage',len(d),m[[k+'_rv'for k in ['gsp','flame','berger','MK']]].count().to_dict())
 print(m[m.KIC.eq(2305283)][['KIC','teff_gspphot','radius_gspphot','mass_gspphot','lum_flame','gsp_rv','flame_rv','berger_rv','MK_rv']].round(4).to_string(index=False))
if __name__=='__main__':query()
