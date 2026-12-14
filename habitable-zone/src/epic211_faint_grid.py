"""Map debiased image response and conservative photocenter exclusion onto mass.

The core and sub-0.1 solar-mass extensions use disjoint new proposal scrambles.
No companion at or above the 0.1 solar-mass cutoff is renormalized away.
These are proposal-averaged frequency weights, not posterior probabilities.
"""
from epic211_joint import *
from epic211_cool import COOL,POP,model,luminosity
FAINT=V/'faint'
RANGE={'ultra':(.075,.10,20),'normal':(.10,M,80)}
def emit_mass():
    m=np.unique(np.r_[np.linspace(.075,.1,251),np.linspace(.1,M,751),.078-1.e-9,.078])
    mam,bh,young,old=luminosity(m)
    table=pd.DataFrame(dict(mass=m,mam=mam,bh5=bh,bh1=young,bh10=old))
    for a in [1,5,10]:
        interp=model(float(a))
        table['rad'+str(a)]=interp(4)(np.log10(m))
        table['temperature'+str(a)]=interp(1)(np.log10(m))
    g=pd.read_csv(TOP/'review211/passband_comparison.csv').dropna(subset=['syn_dKp_minus_dG']).sort_values('mass')
    table['dcolor']=np.interp(m,g.mass,g.syn_dKp_minus_dG)
    assert table.mass.is_monotonic_increasing and np.isfinite(table).all().all()
    assert table.rad5.between(.08,.35).all() and table.temperature5.between(1800,3500).all()
    table.to_csv(FAINT/'stellar.csv',index=False,float_format='%.13g')
def orbits(key):
    t=pd.read_parquet(COOL/f'{key}.parquet')
    r=pd.read_parquet(COOL/f'response_{key}.parquet')
    assert np.array_equal(t.i[t.measure],r.i) and len(t)==2**POP[key][2]
    lo,hi,bins=RANGE[key]
    assert t.m2.between(lo,hi).all()
    t=t.join(r.set_index('i'),on='i',validate='1:1')
    t['blend_p']=t.p
    def detect(tag,h=45.,scale=1.,debias=True):
        def score(v):
            b=t[('weaker_' if tag=='faint'else 'pedestal_')+v] if debias else 0.
            return scale*(t[tag+'_'+v]-b)*(-1 if tag=='minus'else 1)
        return ((score('z')>=h)&(score('e')>=5.)&(score('l')>=5.)&(t.data_z.abs()<h)).to_numpy()
    c1,c2=bound_cfht()
    def cfht(c=c1,offset=.35,mul=1.):return limit(t.cfht.to_numpy(),c)>=t.weak_dg.to_numpy()*mul+offset
    def paired(h=45.,scale=1.):return detect('plus',h,scale)&detect('minus',h,scale)&detect('faint',h,scale)
    ast=t.minimum_dc.to_numpy()>=36.
    af=paired()
    optical=cfht()
    # Stars >15" comprise a separate catalogued-neighbor hypothesis.
    out=t.cfht.to_numpy()>15000.
    base=(~out)&(~ast)&(~af)&(~optical)
    def fraction(ha=ast,ga=af,cf=optical,af_fail=0.,im_fail=0.,miss=0.,wide=0.):
        return np.where(out,wide,np.where(ha,miss,np.where(cf,im_fail,np.where(ga,max(im_fail,af_fail),1.))))
    checks=dict(strict=fraction(),literal=fraction(ga=detect('plus',debias=False)),
        unpaired=fraction(ga=detect('plus')),nominal=fraction(ha=t.actual_dc.to_numpy()>=25.,ga=paired(30.),cf=limit(t.cfht.to_numpy(),c1)>=t.dg.to_numpy()),
        old=fraction(cf=cfht(c2)),color=fraction(cf=cfht(offset=1.0)),relaxed=fraction(ga=paired(30.)),
        half=fraction(ga=paired(scale=.5)),noaf=fraction(ga=False),noseeing=fraction(cf=False),
        noastro=fraction(ha=False),highfloor=fraction(miss=.01,im_fail=.01),outer01=fraction(wide=.01),
        wideonly=fraction(ga=False,cf=False),nothing=np.ones(len(t)))
    assert np.array_equal(checks['strict'],base)
    for label,f in [('01',.01),('02',.02),('05',.05),('08',2/26),('12',3/26),('20',.20)]:
        checks['imaging'+label]=fraction(im_fail=f)
        checks['window'+label]=fraction(af_fail=f)
    def grouped(x):
        val=np.bincount(idx,weights=x,minlength=bins)
        return val/cnt
    edges=np.linspace(lo,hi,bins+1)
    idx=np.searchsorted(edges,t.m2.to_numpy(),side='right')-1
    cnt=np.bincount(idx,minlength=bins)
    assert min(cnt)>1400
    diag=dict(n=cnt,astrometry=grouped(ast),AF=grouped(af),CFHT=grouped(optical),
              outside=grouped(out),missed=grouped(base),plus=grouped(detect('plus')),
              minus=grouped(detect('minus')),faint=grouped(detect('faint')))
    w=prior(t)
    freq={key:grouped(w*weight)for key,weight in checks.items()}
    for k,kw in [('stable',{'close':'stable'}),('smooth',{'close':'smooth'}),('all',{'close':'all'}),
                 ('molusc',{'close':'molusc'}),('pericenter',{'close':'pericenter'}),('thermal',{'ecc':'thermal'}),
                 ('beta',{'ecc':'beta'}),('low',{'ecc':'low'}),('pkg',{'how':'package'})]:
        weight=prior(t,**kw)
        freq[k]=grouped(weight*base)
        if k in ('all','stable','molusc'):freq[k+'_im05']=grouped(weight*checks['imaging05'])
    z=t.a.to_numpy()
    relax=np.interp(np.log10(z),[0.,1.,np.log10(200.)],[0.,.15,1.])
    for a0 in (10.,20.):
        sig=1.16
        wt=.268/(sig*np.sqrt(2*np.pi))*np.exp(-.5*((np.log10(z)-np.log10(a0))/sig)**2)*np.log10(4500/.15)
        freq['winters%d'%a0]=grouped(wt*base*relax)
    # Interpret qpdf as density relative to the original proposal in mass.
    # The unmodelled low-mass interval is added without changing that rate.
    adj=(hi-lo)/(M-.10)
    v=qpdf(t.q.to_numpy())*adj
    item=pd.DataFrame(dict(lo=edges[:-1],hi=edges[1:],**diag,**freq))
    item.to_csv(FAINT/f'{key}_grid.csv',index=False,float_format='%.13g')
    f=pd.DataFrame([dict(mode=k,frequency=np.mean(w*mt*v),detected_or_outside=int(np.sum(mt<1)))
        for k,mt in checks.items()])
    f.to_csv(FAINT/f'{key}_rates.csv',index=False)
    print(key,r.shape,len(t),round(np.mean(v),5),f.iloc[:9].to_string(index=False),flush=True)
if __name__=='__main__':
    FAINT.mkdir(exist_ok=True,parents=True)
    emit_mass()
    for label in sys.argv[1:]:orbits(label)
