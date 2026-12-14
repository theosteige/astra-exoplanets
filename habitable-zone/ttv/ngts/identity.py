"""Conservative post-acquisition identity gate from official source metadata."""
from retrieve import *
def associations(base):
 stars=table(D/'roster.csv')
 m={r['SOURCE_ID']:r for r in table(D/'association/checks.csv')}
 neigh={r['key']:r for r in load(D/'association/neighbors.json')}
 rows=[]
 for s in stars:
  key=s['key'];g=m[key];data=neigh[key]['data']
  assert g['TWOMASS_ID']==s['name_2mass'] and s['NPTS_TOTAL']==g['NPTS_TOTAL'] and s['NPTS']==g['NPTS']
  assert abs(float(g['RA_NGTS'])-float(s['RA_NGTS']))<1.e-7 and abs(float(g['DEC_NGTS'])-float(s['DEC_NGTS']))<1.e-7
  tmag=float(s['tmag']);susp=[u for u in data if u['ID']!=s['tic'] and u['Tmag']is not None and u['sep']<15.]
  nearby=sum(10.**(-.4*(float(v['Tmag'])-tmag))for v in susp)
  target=[u for u in data if u['ID']==s['tic']]
  info=dict(index=int(s['index']),key=key,field=s['field'],host=s['host'],tic=s['tic'],target_tic_sep=target[0]['sep']if target else None,other_tics_inside_15_arcsec=len(susp),relative_sum=nearby,cat_mag=float(g['NGTS_MAG']),catalog_flux=float(g['FLUX_MEAN']),catalog_rms=float(g['FLUX_RMS']),quality_pts=int(g['NPTS']))
  if (base/(key+'.json')).exists():
   j=load(base/(key+'.json'));assert j['star']==s
   a=j['reduced'];r=a['reference_adu_per_s']/info['catalog_flux'];err=a['valid']-info['quality_pts']
   ok=abs(r-1.)<.015 and abs(err)<=.00025*int(g['NPTS_TOTAL']) and bool(target) and target[0]['sep']<10.
   info.update(reduced_flux=a['reference_adu_per_s'],ratio=r,valid=a['valid'],count_diff=err,status='consistent' if ok else 'inconsistent')
  else:info.update(status='missing')
  rows.append(info)
 return rows
def main():
 v=argparse.ArgumentParser()
 v.add_argument('--base',type=Path,default=D/'reduced');v.add_argument('--out',type=Path,default=D/'identity.csv')
 a=v.parse_args();r=pd.DataFrame(associations(a.base));b=r.to_csv(index=False,float_format='%.12g').encode()
 if a.out.exists():assert b==a.out.read_bytes()
 else:save(a.out,b)
 print(r.groupby(['status',r.host.eq('')]).size());print(r.head(7)[['host','status','ratio','count_diff']].to_string(index=False))
if __name__=='__main__':main()
