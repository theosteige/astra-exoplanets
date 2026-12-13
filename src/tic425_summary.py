"""Portable archive of all computed TRICERATOPS inputs and integrations."""
from pathlib import Path
import hashlib,shutil,json,gzip,sys
import pandas as pd,numpy as np
D=Path("results/tic425561347")
S=D/"ap_tr";R=Path("results/bright/validation/425561347")
V=Path("data/validation/425561347")
PKG=Path("release/TOI-2215")
sys.path.insert(0,str(PKG.resolve()))
from audit import rebuild, verify
O=PKG/'validation'
def specifications():
    return sum([(V/f).read_text().splitlines()for f in ['batch_ap.txt','batch_joint.txt']],[])
def cases():
    for file in sorted(R.glob('*_stars.csv')):
        key=file.stem[:-6]
        t,curve,mult,tag,field,scale,N,ns=key.split('_')
        assert mult=='1'
        files=sorted(R.glob(key+'_[0-9]*.csv'))
        yield ('spoc_'+key[len(t)+1:],tag,field,'tic',curve,float(scale),int(ns),int(N),len(files),file,files)
    for spec in specifications():
        tag,field,host,curve,scale,ns,N,r,seed=spec.split(':')
        key=spec.replace(':','_')
        file=S/(key+'_sources.csv')
        files=sorted(S.glob(key+'_[0-9]*.csv'))
        assert all(int(f.stem.split('_')[-1]) in range(int(seed),int(seed)+int(r)) for f in files)
        if files:yield (key,tag,field,host,curve,float(scale),int(ns),int(N),int(r),file,files)
def store():
    O.mkdir(parents=True,exist_ok=True)
    for name in ['soar.csv','loose.csv','425561347_gaia_background.csv','catalogue_summary.json','batch_ap.txt','batch_joint.txt']:
        shutil.copyfile(V/name,O/name)
    tables=[];metadata=[]
    for key,tag,field,host,curve,scale,ns,N,r,file,files in cases():
        # Retain all stars, including impossible tdepth=0 scenarios. Identical
        # scene files receive the same key. Fix gzip time for repeatable builds.
        assert files and file.exists()
        raw=file.read_bytes()
        name='stars_'+hashlib.sha256(raw).hexdigest()[:18]+'.csv.gz'
        (O/name).write_bytes(gzip.compress(raw,mtime=0))
        for k in ['fit_'+tag+'.json','fold_'+tag+'.csv']:
            shutil.copyfile(V/k,O/k)
        info=json.loads((V/('fit_'+tag+'.json')).read_text())
        meta=dict(config=key,phot=tag,field=field,host=host,curve=curve,scale=scale,ns=ns,N=N,planned=r,
                  stars=name,sigma_ppm=info['use']*scale)
        metadata.append(meta)
        for f in files:
            q=pd.read_csv(f,dtype={'ID':str},float_precision='round_trip')
            assert q.trial.nunique()==1 and q.trial.iloc[0]==int(f.stem.split('_')[-1]) and (q.N==N).all()
            q['config']=key
            tables.append(q)
    cfg=pd.DataFrame(metadata)
    d=pd.concat(tables,ignore_index=True)
    r,s=rebuild(d,cfg)
    print(s[['phot','field','host','curve','scale','runs','FPP','NFPP','NFPP_max','nf25_max']].round(8).to_string(index=False))
    print(len(r),'complete integrations. Largest individual runs for core/outer',
          s[s.phot.str.startswith(('core','outer'))][['FPP_max','NFPP_max']].max().to_dict())
    cfg.to_csv(O/'cases.csv',index=False)
    (O/'branches.csv.gz').write_bytes(gzip.compress(d.to_csv(index=False).encode(),mtime=0))
    r.to_csv(O/'integrations.csv',index=False)
    s.to_csv(O/'summary.csv',index=False)
    if '--final'in sys.argv:
        assert len(s)==13+len(specifications())
        verify(O)
        import nearby
        nearby.run(O/'nearby.csv')
        import risk_plot
        (PKG/'figures/sensitivity.html').write_text(risk_plot.render())
        s.to_csv(D/'all_validation.csv',index=False)
if __name__=='__main__':store()
