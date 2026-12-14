"""Additional two input reservations named after the initial static guard."""
from shield import *
def run():
 p=S/'outer/sparsehosts/geometry.csv';t=S/'refs/kepler/ps.csv.gz'
 known={'67512645','459323923'}
 table=pd.read_csv(p,dtype=str);table=table[table.tic.isin(known)];assert set(table.tic)==known
 alt=pd.read_csv(t,dtype=str,keep_default_na=False);alt=alt[alt.tic_id.str.replace('TIC ','').isin(known)]
 assert len(alt)==2 and set(alt.hostname)==set(table.host)
 data=pd.read_csv(D/'metadata.csv',dtype=str).fillna('0')
 coords=data[['ra16','dec16','pmra','pmdec']].astype(float).to_numpy()
 stars=np.column_stack([alt[['ra','dec']].astype(float),np.zeros((2,2))])
 d=distance(coords,stars)
 assert not (known&set(data.TIC)) and not (set(alt.gaia_dr3_id.str.split().str[-1])&set(data.GaiaDR3))and min(d)>400.
 x=dict(reference=digest(t),roster=digest(p),targets=digest(D/'metadata.csv'),ids=table[['host','tic']].to_dict('records'),arcsec=float(min(d)),rows=len(data))
 (D/'supplement.json').write_text(json.dumps(x,indent=1)+'\n');print(x)
if __name__=='__main__':run()
