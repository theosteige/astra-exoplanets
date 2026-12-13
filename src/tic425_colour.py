"""Order-of-magnitude test of the two closest uncatalogued or faint sources.

Compare relative broad-band photon counts to Gaia G and differential LCO zs.
Not a posterior on type, extinction or counterpart identity. Smooth spectra
are used only to diagnose the scale of the red-color problem.
"""
import json,io,hashlib,time,sys
from pathlib import Path
import numpy as np,pandas as pd,requests
from astropy.io.votable import parse_single_table
from bs4 import BeautifulSoup
V=Path('ref/passbands');V.mkdir(exist_ok=True)
D=Path('results/tic425561347/colours');D.mkdir(exist_ok=True)
def get(path,url):
    f=V/path
    if not f.exists():
        r=requests.get(url,timeout=(15,48));r.raise_for_status()
        assert 10<len(r.content)<2500000
        f.write_bytes(r.content)
        f.with_suffix(f.suffix+'.meta').write_text(json.dumps(dict(url=url,sha256=hashlib.sha256(r.content).hexdigest()),indent=1))
        time.sleep(1.)
    return f.read_bytes()
def read(tag):
    return parse_single_table(io.BytesIO(get(tag.replace('/','_')+'.xml','https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID='+tag))).to_table().to_pandas()
def fetch():
    for tag in ['TESS/TESS.Red','GAIA/GAIA3.G','PAN-STARRS/PS1.z','LCOGT/Sinistro.zs']:
        try:
            a=read(tag)
            print(tag,len(a),a.iloc[0].to_list(),a.iloc[-1].to_list(),flush=True)
        except Exception as e:print('filter',tag,str(e)[:116],flush=True)
    b=get('lco.html','https://lco.global/observatory/instruments/filters/PanSTARRS-zs/')
    q=BeautifulSoup(b,'html.parser')
    print(' '.join(q.stripped_strings)[-930:])
    print([i.get('href')for i in q.select('a') if any(x in str(i.get('href')) for x in ['.txt','.csv','.dat','file'])])
if __name__=='__main__' and 'get'in sys.argv:fetch()

from astropy.io import fits
def model(temp):
    url=f'https://ssb.stsci.edu/cdbs/grid/phoenix/phoenixm00/phoenixm00_{temp}.fits'
    cached=V/f'bin_{temp}.npz'
    if not cached.is_file():
        path=get('phoenixm00_index.html','https://ssb.stsci.edu/cdbs/grid/phoenix/phoenixm00/')
        assert url.split('/')[-1].encode() in path
        r=requests.get(url,timeout=(15,100))
        r.raise_for_status()
        with fits.open(io.BytesIO(r.content))as f:
            a=f[1].data
            wave=a['WAVELENGTH'].astype(float)
            assert np.all(np.diff(wave)>0) and wave.min()<4000 and wave.max()>11500
            bins=np.arange(3000.,11302.,2.)
            grid=(bins[:-1]+bins[1:])*.5
            use=(wave>=bins[0])&(wave<bins[-1])
            ix=((wave[use]-3000.)/2.).astype(int)
            # Average energy per wavelength on a common 2 angstrom grid.
            w=np.gradient(wave)[use]
            wt=np.bincount(ix,weights=w,minlength=len(grid))
            d={'wave':grid}
            for n in a.names:
                if n.lower() not in ['g20','g35','g40','g45','g50','g55']:continue
                vals=a[n].astype(float)
                if not (vals[use].max()>0):continue
                v=np.bincount(ix,weights=vals[use]*w,minlength=len(grid))
                ok=wt>0
                d[n.lower()]=np.interp(grid,grid[ok],v[ok]/wt[ok])
            print(temp,len(wave),list(d),flush=True)
            assert len(d)>1
            np.savez_compressed(cached,**d)
            cached.with_suffix('.json').write_text(json.dumps(dict(url=url,sha256=hashlib.sha256(r.content).hexdigest()),indent=2))
        time.sleep(1.5)
    with np.load(cached)as a:return dict(a)
def grid():
    for t in [4800,2000,2200,2500,2800,3000,3200,3500,3800,4200,5200,6000,7000,9000,12000]:
        try:model(t)
        except Exception as e:print(t,str(e)[:118],flush=True)
if __name__=='__main__' and 'grid'in sys.argv:grid()

def curves(w):
    def interp(q):
        q=q[np.argsort(q[:,0])]
        return np.interp(w,q[:,0],np.maximum(0.,q[:,1]),left=0.,right=0.)
    zs=np.loadtxt(io.BytesIO(get('pstr-zs-avg.txt','https://lco.global/documents/8/pstr-zs-avg.txt')))
    zs[:,0]*=10.
    return np.array([interp(read(t).to_numpy())for t in ['GAIA/GAIA3.G','TESS/TESS.Red','PAN-STARRS/PS1.z']]+[interp(zs)])
def colour():
    # Gaia DR3 nominal response as a proxy for the broad G band, plus the
    # nominal TESS response. Test two red filter choices. The measured bare
    # zs filter transmission omits detector and atmosphere. Pan-STARRS z
    # is an alternative red response, not an exact LCO calibration.
    base=model(4800)
    w=base['wave'];tr=curves(w)
    vm=base['g45']
    def light(m):return tr@(m*w)
    def norm(m):
        ratios=light(m)/light(vm)
        return ratios/ratios[0]
    stars=pd.read_csv('release/TOI-2215/inputs/field.csv')
    gp=10.**(-.4*(stars.phot_g_mean_mag-stars.phot_g_mean_mag.iloc[0]))*1.e6
    vals=[]
    avs=np.arange(0.,4.01,.25)
    # Include an intentionally broad smooth extinction range. A simple
    # negative power is a sensitivity assumption, not fitted extinction.
    for file in sorted(V.glob('bin_*.npz')):
        temp=int(file.stem.split('_')[-1]);m=model(temp)
        for grav,shape in m.items():
            if grav=='wave':continue
            for av in avs:
                y=shape*10.**(-.4*av*(5500./w)**1.35)
                gg,tt,rr,zz=norm(y)
                if not np.isfinite(tt+rr+zz):continue
                for j in [1,2]:
                    vals.append(dict(j=j,temp=temp,logg=int(grav[1:])*.1,av=av,g_ppm=gp[j],t_ppm=gp[j]*tt,
                                     ps1_ppm=gp[j]*rr,zs_ppm=gp[j]*zz,
                                     zlow=gp[j]*min(zz,rr),zhigh=gp[j]*max(zz,rr)))
    z=pd.DataFrame(vals)
    z.to_csv(D/'synthetic.csv',index=False,float_format='%.8g')
    rows=[]
    for j,d in z.groupby('j'):
        print('star',j,'G ppm',round(d.g_ppm.iat[0],1),'max T',round(d.t_ppm.max(),1))
        for barrier in [900,1000,1150,1256,1500,2000,3000,6000]:
            u=d[d.t_ppm>=barrier]
            val=lambda x:round(float(x),1)
            r=dict(j=j,threshold=barrier,n=len(u),z_min=val(u.zlow.min()),z_median=val(u.zlow.median()))
            print(r)
            rows.append(r)
    pd.DataFrame(rows).to_csv(D/'limits.csv',index=False)
    info=[json.loads(p.read_text())for p in sorted(V.glob('bin_*.json'))+sorted(V.glob('*.meta')) if not ('Sinistro' in p.name or 'index' in p.name)]
    (D/'sources.json').write_text(json.dumps(info,indent=1))
if __name__=='__main__' and 'colour'in sys.argv:colour()

def sensitivity():
    rows=[];log=[]
    loc=D.parent/'lco'
    z=pd.read_csv(loc/'diff.csv')
    x=pd.read_csv(loc/'diff_inject.csv')
    for (s,m),a in z[(z.include=='both')&(z.source<=2)].groupby(['source','mode']):
        for k in ['all']+sorted(z.inst.unique()):
            b=a if k=='all'else a[a.inst!=k]
            w=b.err**-2;value=np.average(b.flux,weights=w)
            rows.append(dict(j=s,mode=m,omit=k if k!='all'else 'none',n=len(b),z_ppm=value,formal=w.sum()**-.5))
            if m<1:continue
            v=x[(x.source==s)&(x['mode']==m)&x.id.isin(b.id)]
            for (amp,dx,dy),g in v.groupby(['amount','dx','dy']):
                gain=np.average(g.gain,weights=g.err**-2)
                log.append(dict(j=s,mode=m,omit=k if k!='all'else 'none',depth=amp,dx=dx,dy=dy,gain=gain))
    a=pd.DataFrame(rows);b=pd.DataFrame(log)
    print('leave-one-camera sensitivity, ppm')
    print(a.groupby('j').z_ppm.agg(['min','max']))
    print('response range for shifts below 0.2 arcsec, including leave-one')
    print(b.groupby('j').gain.agg(['min','median','max']))
    print('response range for matched positions')
    print(b.query('dx==0 and dy==0').groupby('j').gain.agg(['min','median','max']))
    a.to_csv(D/'camera.csv',index=False)
    b.to_csv(D/'response.csv',index=False)
if __name__=='__main__' and 'sensitivity'in sys.argv:sensitivity()
