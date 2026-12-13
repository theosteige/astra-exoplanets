"""Sensitivity to independent flags informed by contemporaneous stars."""
from hip_ffi_sky import *
def run():
    rows=[]
    for s in secs:
        for mode,key in [('simple','raw20'),('column','pld25'),('column','raw25')]:
            z=pd.read_parquet(D/f'ffi_{s}_{mode}.parquet')
            for k in ['none','peer75','peer50','peer35','peerflag','both']:
                keep=cut(z,k)
                g=z.loc[keep]
                a,fl=measure(g,s,key)
                u=abs(z.t-CEN[s])<.125
                a.update(mode=mode,cut=k,excluded=sum(u&~keep),avail=sum(u),
                         rms=np.std(fl.flat+fl.depth),exc=np.max(abs(fl.flat+fl.depth)))
                rows.append(a)
    v=pd.DataFrame(rows)
    v.to_csv(D/'peer_checks.csv',index=False)
    print(v[(v.sec.isin([97,107,108]))&(v.key=='raw20')][['sec','cut','avail','excluded','depth','lo','hi','delta','exc','rms']].round(1).to_string(index=False))
if __name__=='__main__':run()
