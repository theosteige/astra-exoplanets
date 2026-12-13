"""Test unchanged clocks on declared discovery extensions. Never open a reserved file."""
from hybrid_ffi import *
from profile_events import extract,measure,visit,template
from find import delta,mad
RPT=Path(__file__).resolve().parents[1]/'reports'
def fixed(data,pred):
    sign=pred['sign'];p=pred['period'];t0=pred['btjd'];d=pred['hours']/24
    rows=[]
    for m,t,f,s,exp in data:
        if not len(t):continue
        j0=int(np.ceil((t.min()-t0-.5*d)/p));j1=int(np.floor((t.max()-t0+.5*d)/p))
        for j in range(j0,j1+1):
            tc=t0+j*p;sl=slice(*np.searchsorted(t,[tc-d*3.1,tc+d*3.1]))
            for label,arr in [('corrected',f),('alternate',s)]:
                x=(t[sl]-tc)/d
                y=arr[sl];e=exp[sl]/86400/d
                if len(x)<6:continue
                h=np.mean([np.clip((.50-abs(x+e*k/10))/.14,0.,1.) for k in np.arange(-4.5,5)],axis=0)
                tr=h>.02;base=(abs(x)>.69)
                if min(sum(x<-.69),sum(x>.69))<3 or sum(h)<1.1:continue
                w=exp[sl]/np.median(exp[sl])
                z=(y/np.median(y)-1.)*1e6
                white=max(30.,mad(np.diff(z))/np.sqrt(2.))
                X=np.column_stack([np.ones_like(x),x,-h])
                # Use robust outlier rejection only in the sidebands.
                W=np.array(w,dtype=float)
                for k in range(3):
                    H=X.T@(W[:,None]*X)
                    if np.linalg.cond(H)>1.e6:break
                    cov=np.linalg.inv(H);beta=cov@(X.T@(z*W));res=z-X@beta
                    sigma=max(white,mad(res[base]))
                    W=np.where(base,w*np.clip(1-(res/sigma/5.)**2,0.,1.)**2,w)
                else:
                    dep=beta[-1];err=np.sqrt(cov[-1,-1])*sigma
                    rows.append(dict(sector=int(m['SECTOR']),kind=m['kind'],cycle=j,btjd=tc,channel=label,sign=sign,raw_ppm=dep,err_ppm=err,signed_z=sign*dep/err,expected_signed_ppm=sign*pred['depth_ppm'],n=int(sum(tr)),coverage=sum(e*h)/.86,sha256=m['sha256'],retrieved=m['utc']))
    return rows
def evaluate(folder,fetch=False):
    f=RPT/folder/'triggers.json'
    digest=sha(f)
    if digest!=f.with_suffix('.sha256').read_text().split()[0]:raise ValueError('trial digest')
    meta=json.loads(f.read_text());tics=[u['tic']for u in meta['trials']]
    for k,v in meta['design'].items():assert sha(Path(k))==v
    t,d=check_inputs()
    data={r.tic:r for r in t[t.tic.isin(tics)].itertuples(index=False)}
    rows=[];log=[]
    for tr in meta['trials']:
        tic=tr['tic']
        if not tr['ffi_discovery']:continue
        assert set(tr['ffi_discovery'])==set(d[tic])
        if fetch:read_one(data[tic],d[tic])
        if not loc(tic).exists():continue
        with np.load(loc(tic))as a:rec=json.loads(a['m'].tobytes())
        assert rec['tic']==tic and rec['allowed']==sorted(d[tic])
        obs=list(load(tic));assert set(m['SECTOR']for m,*_ in obs).issubset(set(d[tic]))
        log.append(rec)
        for kind in ['selected','bright']:
            if not tr[kind]:continue
            new=fixed(obs,tr[kind])
            for r in new:
                r['tic']=tic;r['clock']=kind
                r['source_sha']=digest
                r['after_trigger']=r['retrieved']>meta['utc']
                rows.append(r)
            print(tic,kind,len(obs),[(k['sector'],round(k['raw_ppm']),round(k['err_ppm']),round(k['signed_z'],2))for k in new if k['channel']=='corrected'],flush=True)
    (f.parent/'extension_inputs.json').write_text(json.dumps(log,indent=2)+'\n')
    pd.DataFrame(rows).to_csv(f.parent/'extension.csv',index=False)
if __name__=='__main__':evaluate(sys.argv[1],'--get'in sys.argv)
