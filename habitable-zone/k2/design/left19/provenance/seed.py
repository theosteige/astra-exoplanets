from pathlib import Path
import pandas as pd,numpy as np,gzip,json,sys
root=Path('design/host_inventory');D=Path('tmp/left')
x=pd.read_csv(D/'hosts.csv',dtype={'epic':str,'tid':str,'Gaia':str})
select=(x.cohort=='hosts')|(x.prior.isna()&x.prv.le(45.)&x.r.le(.56)&x.snr1.ge(.55))
g=x[select].copy()
stars=[]
for p in sorted(root.glob('tic_*.json.gz')):
 q=json.loads(gzip.decompress(p.read_bytes()))
 stars+=q['data']
s=pd.DataFrame(stars).drop_duplicates('ID');s['tid']=s.ID.astype(str)
print('TIC',len(s),len(g),g.tid.isin(s.tid).sum())
print('missing',g.loc[~g.tid.isin(s.tid),'epic'].tolist()[:12])
z=g.merge(s[['tid','GAIAmag','GAIA','rad','TWOMASS','Teff','Kmag']],on='tid',how='left')
z['source_id']=z.Gaia
z['GAIAmag']=z.GAIAmag.fillna(z.kp+.60)
z['G']=z.GAIAmag
z['idproof']=[str(v).endswith(str(w)) and str(a)==str(b) for v,w,a,b in zip(z.tm_name,z.TWOMASS,z.Gaia,z.GAIA)]
z['ntic']=1
z['visits']=z.campaigns
z['ra_ep']=z.xra;z['dec_ep']=z.xdec;z['p_rv']=z.prv;z['mag']=z.kp;z['rm']=z.mann_r;z['tc']=z.t
z['good']=True;z['primary']=True
z['old_prior']=z.prior;z['old_excl']=z.exclusions
z=z.drop(columns=['GAIA','prior','exclusions','two_min','overlap'])
z.to_csv(D/'classified.csv.gz',index=False)
print(z[['epic','tid','kp','G','r','p_rv','snr1','old_excl','idproof']].sort_values('snr1',ascending=False).head(7).round(3).to_string(index=False))
print('Identity proof',z.idproof.sum(),len(z))
