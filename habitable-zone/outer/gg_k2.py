"""Latest K2 guard with positions anchored at both J2000 and 2016."""
from gg_prior import *
def edge():
    p=Path('../k2/tmp/interlock/member.csv');out=U/'interlock.json'
    if out.exists()or(U/'time_lock.json').exists():raise ValueError('sealed')
    if dig(p)!='089d7b37122118f4317a416e9e92c095ddf54cca9dbc10781112da336dba0959':raise ValueError('change')
    cols='epic tid Gaia ra dec pmra pmdec'.split();arr=pc.read_csv(p,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols,column_types={k:pa.string()for k in cols})).to_pylist()
    epochs=[1991.,2000.,2016.,2020.,2026.,2028.];g,=read(U/'stars.csv')
    ra,dec,pmra,pmdec=[np.array([num(r[k])for r in arr])for k in cols[3:]]
    if not np.isfinite(ra+dec).all():raise ValueError('sky')
    mu_ra=np.nan_to_num(pmra)/3.6e6/np.cos(np.deg2rad(dec));mu_dec=np.nan_to_num(pmdec)/3.6e6
    near=min(np.min(angle(g,ra+mu_ra*(yr-a),dec+mu_dec*(yr-a),ep))for ep in epochs for yr in epochs for a in (2000.,2016.))
    same=sum(x['tid']==g['tic']or x['Gaia']in (g['source_id'],'4572835535272064768')for x in arr)
    if len(arr)!=151 or near<=400. or same:raise ValueError('collision')
    jwrite(out,dict(utc=now(),source=str(p),sha=dig(p),n=len(arr),columns=cols,epochs=epochs,anchors=[2000.,2016.],sep=near,identity=same))
    print('K2',len(arr),near,same)
if __name__=='__main__':edge()
