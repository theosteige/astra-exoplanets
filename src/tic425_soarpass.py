"""Bandpass check for the SOAR I contrast limits against sampled stellar SEDs.

Digitize the iXon and older Luca combined filter/QE profiles in Fig. 1 of
Tokovinin et al. (2018), never using contrast from other stars. Only the 2020
measurement on TIC 425561347 enters the contrast curve. Differential stellar
magnitudes are expressed relative to a 4800 K log g=4.5 solar metallicity model.
This is a photometric sensitivity test, not a recalibration of the instrument.
"""
from tic425_colour import V,D,model,get,curves
from pathlib import Path
import numpy as np,pandas as pd,shutil,hashlib,json
import pymupdf,subprocess
def bandpasses():
    url='https://www.ctio.noirlab.edu/~atokovin/papers/SOAR16.pdf'
    cache=V/'SOAR16.pdf'
    data=cache.read_bytes() if cache.exists() else subprocess.check_output(['curl','--proto','=https','--proto-redir','=https','-fLsS','--max-time','60',url])
    assert hashlib.sha256(data).hexdigest()=='e397f443538071c2dfcffbcd03ee79aa05d1a80b7f13da8d97e946932e99eb48'
    if not cache.exists():cache.write_bytes(data)
    with pymupdf.open(stream=data,filetype='pdf') as pdf:
        shapes=pdf[1].get_drawings()
    left,_,right,bottom=shapes[0]['rect'];top=shapes[94]['rect'].y0
    assert abs(left-86.896)<.01 and abs(top-64.629)<.01
    out={}
    for k,n in [('ixon',217),('luca',219)]:
        trace=shapes[n]['items']
        pts=np.asarray([list(it[1])for it in trace]+[list(trace[-1][2])])
        nm=600.+500.*(pts[:,0]-left)/(right-left)
        qe=.80*(bottom-pts[:,1])/(bottom-top)
        assert np.all(np.diff(nm)>0) and .235<qe.max()<.79 and abs(nm[qe.argmax()]-760.)<1.
        out[k]=(nm,qe)
    return out,dict(url=url,page=2,figure=1,sha256=hashlib.sha256(data).hexdigest(),curves='iXon-888 and Luca, instrumental filter and QE, piecewise linear')
def test():
    filters,meta=bandpasses()
    f=model(4800)
    w=f['wave']
    T=curves(w)[1]
    out=[]
    for name,(nm,qe) in filters.items():
        I=np.interp(w*.1,nm,qe,left=0.,right=0.)
        def colour(y):
            return -2.5*np.log10((T@(w*y))/(I@(w*y)))
        ref=colour(f['g45'])
        for file in sorted(V.glob('bin_*.npz')):
            temp=int(file.stem.split('_')[-1])
            for grav,shape in model(temp).items():
                if grav=='wave':continue
                for av in np.arange(0.,4.01,.25):
                    y=shape*10.**(-.4*av*(5500./w)**1.35)
                    d=colour(y)-ref
                    if not np.isfinite(d):continue
                    out.append(dict(camera=name,temp=temp,logg=int(grav[1:])*.1,av=av,deltaT_minus_deltaI=d))
    a=pd.DataFrame(out)
    a.to_csv(D/'soar_grid.csv',index=False,float_format='%.8g')
    z=[]
    for name,b in a.groupby('camera'):
        for sel,c in [('all',b),('dwarfs',b[(b.logg>=4.)&(b.temp>=2800)&(b.temp<8000)])]:
            v=c.deltaT_minus_deltaI
            q=c.loc[v.idxmin()]
            z.append(dict(camera=name,subset=sel,count=len(v),min_delta=v.min(),max_delta=v.max(),at_T=q.temp,at_g=q.logg,at_Av=q.av,
                       exceeds_025=int((v<-.25).sum()),exceeds_075=int((v<-.75).sum())))
    pd.DataFrame(z).to_csv(D/'soar_test.csv',index=False)
    print(pd.DataFrame(z).round(5).to_string(index=False))
    (D/'soar_source.json').write_text(json.dumps(meta,indent=1)+'\n')
    for stem in ['soar_source.json','soar_test.csv','soar_grid.csv']:
        shutil.copyfile(D/stem,Path('release/TOI-2215/checks/colours')/stem)
if __name__=='__main__':test()
