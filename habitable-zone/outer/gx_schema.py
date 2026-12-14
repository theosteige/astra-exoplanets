"""Static field dictionary for Gaia DR4 visits, cross-identifications and credits."""
from nv_base import *
U=Path('gaiaultra')
END='https://gea.esac.esa.int/tap-server/tap/sync'
def safe():
    if (U/'time_lock.json').exists()or(U/'allocation.json').exists():raise FileExistsError('sealed')
    U.mkdir(exist_ok=True)
def metadata(sql,expected):
    if not sql.startswith('SELECT ')or ';'in sql:raise ValueError('read-only metadata')
    args={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':sql}
    r=requests.post(END,data=args,timeout=(10,90),headers={'User-Agent':'CoolHostArchiveStudy/1.0'})
    info=dict(endpoint=END,utc=now(),query=sql,sha256=sha(r.content),nbytes=len(r.content),status=r.status_code)
    if r.status_code!=200:raise ValueError('status '+str(r.status_code))
    a=list(csv.DictReader(io.StringIO(r.content.decode('utf-8-sig'))))
    if not a:raise ValueError('empty metadata')
    lower=[{k.lower():v for k,v in t.items()}for t in a]
    if list(lower[0])!=expected:raise ValueError('unexpected columns '+str(list(lower[0])[:12]))
    if any(list(t)!=expected for t in lower):raise ValueError('fields')
    return lower,info
def schema():
    safe();f=U/'schema.csv.gz'
    if not f.exists():
        names=['table_name','column_name','description','unit']
        q="SELECT "+','.join(names)+" FROM TAP_SCHEMA.columns WHERE table_name IN ('gaiadr4.gaia_source','gaiadr4.dr3_neighbourhood','gaiadr4.vari_planetary_transit','gaiadr4.epoch_photometry')"
        a,r=metadata(q,names);write(f,a);jwrite(U/'schema.json',dict(r,output=dig(f)))
    a=read(f);print(Counter(t['table_name']for t in a))
    for t in a:
        if t['table_name'].endswith('neighbourhood')or t['column_name']in {'phot_g_n_obs','astrometric_matched_transits','visibility_periods_used','phot_g_mean_flux_error','phot_g_mean_flux'}:print(t['column_name'],t['description'][:95])
if __name__=='__main__':schema()
