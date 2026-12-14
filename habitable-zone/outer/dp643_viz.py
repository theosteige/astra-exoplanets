from dp_gaia import *
def resolve():
    f=DST/'star643_viz.csv';m=f.with_suffix('.json')
    if f.exists()or m.exists()or shutil.disk_usage('.').free<10*1024**3:raise ValueError('existing')
    fields='TIC RAJ2000 DEJ2000 HIP 2MASS GAIA pmRA pmDE Tmag'.split()
    opts={'-source':'IV/39/tic82','-out':','.join(fields),'-out.max':'40','-c':'253.8514203 -8.3265763','-c.rs':'145','Tmag':'<14'}
    h,b=get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',opts,50)
    if h.get('status')==200:
        r=[x for x in b.decode('utf-8-sig').splitlines()if x.strip()and not x.startswith('#')]
        if r and r[0].split('\t')==fields:
            j=next(n for n in [1,2]if set(''.join(r[n].split('\t')))<={'-'})
            a=[dict(zip(fields,(t.strip()for t in x.split('\t')),strict=True))for x in r[j+1:]]
            if len(a)>=40 or any(not x['TIC'].isdigit()for x in a):raise ValueError('TIC issue')
            write(f,a);h.update(digest=dig(f),n=len(a));print('TIC8',len(a),[x for x in a if x['2MASS']=='16552527-0819207'])
        else:print('header',r[:1])
    jwrite(m,h);print(h.get('status'),h.get('n'))
if __name__=='__main__':resolve()
