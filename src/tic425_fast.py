"""Higher time resolution consistency test. Exposure times overlap discovery data."""
from tic425_phot import *
from lightcurves import readproduct
from multi_residual import lc2
import tic425_phot as phot
import io
D=HOME/'fast';D.mkdir(exist_ok=True)
def fetch():
    m=body(0)
    a=pd.read_csv(HOME/'priority/mast.csv')
    for r in a[(a.provenance_name=='SPOC')&(a.t_exptime==20)].itertuples():
        s=int(r.sequence_number)
        assert r.obs_id.endswith('a_fast')
        name=r.obs_id+'-lc.fits'
        f=Path('data/focused')/str(T)/f'fast_{s}.npz'
        if f.exists():continue
        x,meta=readproduct((T,s,name))
        assert abs(meta['TIMEDEL']*86400.-20.)<.01
        keep=abs(delta(x['TIME'],m.period,m.epoch))<1.05
        buf=io.BytesIO()
        np.savez_compressed(buf,**{k:v[keep]for k,v in x.items()})
        meta['subset_sha256']=sha(buf.getvalue())
        save(f,buf.getvalue());save(f.with_suffix('.json'),json.dumps(meta,indent=1).encode())
        print(s,len(x['TIME']),keep.sum(),np.sum(keep&(x['QUALITY']==0)),meta['CROWDSAP'],flush=True)
def compare():
    orig=phot.lc
    phot.lc=lambda t,s,mode='pdc':lc2(t,s,mode) if mode.startswith('fast') else orig(t,s,mode)
    m=body(0)
    rows=[]
    for src in ['fast','fast_sap','pdc','sap']:
        for how in ['sub','mask','free']:
            for deg in [1,2]:
                for bw in ([1,3,6]if src.startswith('fast')else[1]):
                    g=[]
                    for s in [67,92,94]:
                        for k,cy,tc in events(s):
                            if k:continue
                            w=region(s,cy,src,how,deg,binwin=bw)
                            if w is None:continue
                            a=getcurve(w)
                            if a is None:continue
                            g.append((w,a))
                    for sel in ['all','omit94']+list(range(len(g))):
                        a=[v for i,(w,v)in enumerate(g) if sel=='all'or(sel=='omit94'and w.s!=94)or i==sel]
                        if not len(a):continue
                        cy=sel if isinstance(sel,str) else str(g[sel][0].cy)
                        rows.append(dict(src=src,how=how,degree=deg,bw=bw,sel=cy,nvisit=len(a),**joint(a,m.depth)))
    df=pd.DataFrame(rows)
    df.to_csv(D/'depths.csv',index=False)
    print(df.query('sel=="all" and degree==1 and bw==1').round(3).to_string(index=False))
if __name__=='__main__':
    for k in sys.argv[1:]:globals()[k]()
