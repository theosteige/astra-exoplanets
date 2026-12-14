"""Post-allocation pre-measurement check of the finalized 152 K2 C19 directions."""
from co_time import *
def run():
    p=Path('../k2/design/tail19/sample.csv')
    if dig(p)!='e043daa64210499346ca9e82201a1c514da52663639be8a550e755baa2064e0e':raise ValueError('K2 input')
    a=read(p);assert len(a)==152
    bas=np.array([sky(x)for x in a]);v=vec(np.array([num(x['ra16'])for x in a])+11.*np.array([num(x['pmra'],0)for x in a])/3600000./np.cos(np.radians([num(x['dec16'])for x in a])),np.array([num(x['dec16'])for x in a])+11.*np.array([num(x['pmdec'],0)for x in a])/3600000.)
    points=np.nan_to_num(v,nan=100.);tree=cKDTree(np.vstack([bas,points]));out=[]
    for key,q in [('protected proposal',pre()),('scientific positions',shortlist()),('prior KPF',read('kpf/hosts.csv')),('prior APF',read('pfs/hosts.csv')),('all CORALIE inventory',read(C/'grouped.csv'))]:
        d,j=tree.query([sky(x)for x in q]);sep=2*np.degrees(np.arcsin(d/2))*3600.
        ix=int(np.argmin(sep));tics={norm(t).replace('TIC','')for t in ([*TIC]if key=='scientific positions'else [x.get('tic','')for x in q])}
        same=sorted(set(z['tid']for z in a)&(tics-{''}))
        out.append(dict(role=key,points=len(q),n400=int(np.sum(sep<400)),min_arcsec=round(float(sep[ix]),2),epic=a[j[ix]%len(a)]['epic'],label=q[ix].get('target_name',q[ix].get('host','')),tic_hits=' '.join(same)))
        print(out[-1])
        if key!='all CORALIE inventory'and (np.any(sep<400)or same):raise ValueError('K2 overlap')
    f=C/'tailguard.csv';write(f,out)
    jwrite(f.with_suffix('.json'),dict(sha256=dig(p),source='k2/design/tail19/sample.csv',output=dig(f),utc=now()))
if __name__=='__main__':run()
