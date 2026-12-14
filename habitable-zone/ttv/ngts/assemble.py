"""Build the immutable allocation from published source metadata only."""
from proposed import *
from screen import *
from scipy.spatial import cKDTree
import datetime
def coords(x):
 a,b=np.radians(x.ra.astype(float).to_numpy()),np.radians(x.dec.astype(float).to_numpy())
 return np.column_stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)))
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,v):p.write_text(json.dumps(v,indent=1,allow_nan=False)+'\n')
def run():
 assert not (D/'allocation.json').exists()
 p,u=initial()
 ph=pd.read_csv(D/'phstars.csv.gz').set_index('tic').n_subjects
 a=pd.read_csv(D/'exposures.csv',dtype={'GAIA_DR2_ID':str})
 x=pd.read_csv(D/'tic_mast.csv',dtype={'gaia2':str,'source_id':'int64'})
 counts=x.source_id.value_counts()
 x=x[x.source_id.map(counts)==1]
 s=p.merge(x[['source_id','tic','gaia2','tmass','tmag']].rename(columns={'tmag':'tic_tmag'}),on='source_id',how='left',validate='1:1')
 s=s.merge(a,left_on='key',right_on='SOURCE_ID',validate='1:1')
 s['tic']=s.tic.fillna(-1).astype('int64');s['ph_subjects']=s.tic.map(ph).fillna(0).astype(int)
 assert (s[s.tic>0].tmass==s[s.tic>0].name_2mass).all()
 terms=combined()
 for v in s.itertuples():
  if v.tic>0:
   for n in (v.tic,v.gaia2):
    if pd.notna(n)and str(n)not in terms[v.key]:terms[v.key].append(str(n))
 f=check(terms);save(D/'crossprior.json',f)
 # Three short-numeral matches are measured values of unrelated sources. Record
 # object paths and setting before overriding these particular numeric collisions.
 unrelated={('exo_records.zip','466736332-tce-464.json','35830'):'negative value in TIC 466736332 array',('sky_records.zip','roman-1049-wfi17-moving-source.md','94778'):'fraction of 0.94778',('exo_toi.dat','exo_toi.dat','94778'):'fraction of 1.94778'}
 reviews={k:[dict(file=a,member=b,term=c,review=unrelated.get((a,b.split('/')[-1],c)))for a,b,c in hits]for k,hits in f['hits'].items()if hits}
 save(D/'reviews.json',reviews)
 s['hit']=s.key.map(lambda k:any(not v['review']for v in reviews.get(k,[])));s['physical']=(s.rad>0)&(s.tic>0)&((s.tic_tmag-s.tmag).abs()<=.75)
 # Any confirmed PHNGTS candidate from Table 4 is excluded. Other volunteered subjects
 # are flagged for public-thread and ephemeris checks if an actual signal appears.
 weak=set([165227846,135251751,125925505,125759305,180997904])
 assert not s.tic.isin(weak).any()
 print('Crossprior',[(k,v[:2])for k,v in f['hits'].items()if v][:9],flush=True)
 print('count',len(x),sum(s.tic<0),sum(s.hit),sum(~s.physical),'PH',sum(s.ph_subjects>0),flush=True)
 print('PH bright',s[s.ph_subjects>0][['key','tic','ph_subjects','priority']].sort_values('priority').head(7).to_string(index=False))
 ext=ROOT/'k2/design/host_inventory/census.csv.gz';e=pd.read_csv(ext,usecols=['ra','dec','tid']).dropna(subset=['ra','dec'])
 s['more_guard']=2*np.arcsin(cKDTree(coords(e)).query(coords(s))[0]/2)*206264.806
 s['reason']=np.select([s.hit,~s.physical,s.more_guard<=315.,s.tic.isin(e.tid)],['local_prior','alias_or_magnitude','K2_extra','K2_TIC'],default='')
 # Distinct NGTS fields sometimes overlap. Keep the strongest direction on each close pair.
 tree=cKDTree(coords(s));closed=set();take=[]
 for j,r in s.iterrows():
  if r.reason or j in closed:
   if not r.reason:s.loc[j,'reason']='near_another'
   continue
  take.append(j);closed.update(tree.query_ball_point(coords(s.loc[[j]])[0],315./206264.806))
 s['active']=s.index.isin(take)
 s.to_csv(D/'disposition.csv',index=False,float_format='%.12g')
 science=s.loc[take].copy();science['role']='science';science['host']=''
 c=u.drop_duplicates('hostname').copy();c['key']=c.SOURCE_ID
 c['source_id']=c.gaia_dr3_id.str.split().str[-1].astype('int64');c=c[['source_id','key','hostname','tic','ra','dec','sy_tmag','st_rad','st_mass','st_teff','TWOMASS_ID']].rename(columns=dict(hostname='host',sy_tmag='tmag',st_rad='rad',st_mass='mass',st_teff='teff',TWOMASS_ID='name_2mass'))
 c=c.merge(a,left_on='key',right_on='SOURCE_ID',validate='1:1')
 c['role']='control';c['ph_subjects']=c.tic.map(ph).fillna(0).astype(int)
 cols='role key source_id tic name_2mass host ra dec tmag rad mass teff GAIA_DR2_ID field camera RA_NGTS DEC_NGTS NPTS NPTS_TOTAL start_day end_day ph_subjects'.split()
 more='gaia2 pmra pmdec ruwe guard more_guard gcns_sep p_venus p_mars ecl gb total nL n111 sn16 sn24 snTest16 snTest24 priority weight'.split()
 z=pd.concat([c[cols],science[cols+more]],ignore_index=True)
 assert len(z)==len(science)+7 and z.source_id.nunique()==len(z)
 z['index']=np.arange(1,len(z)+1)
 z.to_csv(D/'roster.csv',index=False,float_format='%.12g')
 u[['pl_name','hostname','SOURCE_ID','tic','pl_orbper','pl_tranmid','pl_trandur','pl_rade','depth']].to_csv(D/'published.csv',index=False)
 loc=pd.read_csv(H/'visits.csv.gz')
 loc=loc[loc.source_id.isin(science.source_id)].copy();loc['role']='test';loc['release']='none'
 loc.sort_values(['source_id','sec']).to_csv(D/'withheld.csv.gz',index=False,float_format='%.5f',compression=dict(method='gzip',mtime=0))
 zguard=2*np.arcsin(cKDTree(coords(z)).query(coords(z),k=2)[0][:,1]/2)*206264.806
 print('FINAL',len(z),len(science),int((science.rad<.25).sum()),len(loc),int(z.NPTS_TOTAL.sum()),zguard.min(),science.guard.min(),z.field.nunique(),flush=True)
 print('Old hits',s[~s.active][['key','tic','priority','reason']].head(20).to_string(index=False))
 inventory={'guards':json.loads((H/'sources.json').read_text()),'extra_guard':{'rows':len(e),'digest':digest(ext),'name':'k2/design/host_inventory/census.csv.gz'},'safety':'No controls use TESS. All science exposures from any other mission remain sealed.','manual':[{'name':'GJ 4333','coord':[350.40604,17.29039]},{'name':'K2-146','coord':[130.026779,19.092878]},{'name':'TIC 178927572','coord':[199.67312,-10.3674]},{'name':'Teegarden','coord':[43.2537,16.85]}]}
 save(D/'guards.json',inventory)
 sources={}
 for n in ['release154','eso342','npts','safcat.NGTS_SOURCE_CAT_V2Columns','safcat.NGTS_LC_V2Columns',*['npts%03d'%i for i in range(0,189,50)]]:
  m=json.loads((M/(n+'.json')).read_text());sources[n]=m
 for v in s.itertuples():
  n='tic_cone_'+str(v.source_id);p=M/(n+'.json')
  if p.exists():sources[n]=json.loads(p.read_text())
 save(D/'source_receipts.json',sources)
if __name__=='__main__':run()
