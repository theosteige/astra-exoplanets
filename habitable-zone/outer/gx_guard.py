"""Static anti-join for Gaia photometry planning, including all current K2 and FFI releases."""
from gx_gcns import *
from hx_guard import all_sources,ids,idstring,sky,track,pos
from hx_audit import programs,labels_only,coords
from hx_power import HXR
from hx_match import fieldlist
YEARS=(2000.,2008.,2014.,2016.,2020.,2024.,2027.)
def programmes():
    for role,tag,fields in all_sources():yield tag,fields
    for tag,p in programs():
        if p.name=='sample.csv':continue
        keep=[k for k in 'tid tic TIC source_id Gaia GaiaDR3 ra16 dec16 ra dec pmra pmdec _RA _DE'.split()if k in columns(p)]
        if keep:yield 'extra-'+str(p).removeprefix('../'),fieldlist(p,keep)
    for file in ('../ttv/eclipse/guard.csv','../ffi2/metadata/eligible.csv.gz','../astra-exoplanets/habitable-zone/temper/roster.csv.gz','../survey/controls.csv','../survey/automated.csv','../astra-exoplanets/habitable-zone/survey/stars.csv','hires25/priority.csv'):
        p=Path(file);keep=[k for k in 'tid tic TIC source_id Gaia GaiaDR3 ra16 dec16 ra dec pmra pmdec _RA _DE'.split()if k in columns(p)]
        if keep:yield 'extra-'+str(p).removeprefix('../'),fieldlist(p,keep)
    yield 'rv-forecasts',({k:t.get(k)for k in 'name tic target_name ra_deg dec_deg'.split()}|dict(ra=t.get('ra_j2000'),dec=t.get('dec_j2000'))for bank in ['rv_neon','rv_coord','rv_infrared']for f in sorted((Path('..')/bank/'predictions').glob('frozen*.json'))for t in json.loads(f.read_bytes())['predictions'])
    yield 'epic-directed',[dict(tic=49710644,source_id=2436606380916952704)]
def main():
    safe()
    if dig(U/'gcns.csv.gz')!=json.loads((U/'gcns.json').read_bytes())['selected']:raise ValueError('selection')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);a=read(U/'gcns.csv.gz');n=len(a);v=[ids(t)for t in a]
    data=np.array([[num(r[k])for k in ['ra16','dec16','pmra','pmdec']]for r in a]);ra,dec,x,y=data.T
    pos0=np.vstack([vec(ra+(e-2016)*x/3600000./np.cos(np.radians(dec)),dec+(e-2016.)*y/3600000.)for e in YEARS])
    output=[];hits=defaultdict(list);short=np.full(n,np.inf);nearest=['']*n
    for name,rr in programmes():
        labels=set();h=hashlib.sha256();m=0;seen=[]
        for r in rr:
            z=labels_only(r);q=coords(r);w=track(r,q)if q is not None else[]
            labels.update(z);seen.extend(w);m+=1
            h.update(json.dumps([sorted(z),[pt.tolist()for pt in w]]).encode())
        d=cKDTree(seen).query(pos0)[0].reshape(len(YEARS),n).min(axis=0)*206265. if seen else np.full(n,np.inf)
        count=0
        for j in range(n):
            exact=bool(labels&v[j])
            if d[j]<short[j]:short[j]=d[j];nearest[j]=name
            if exact or d[j]<=400.:
                hits[j].append(name+('=id'if exact else''));count+=1
        output.append(dict(name=name,records=m,points=len(seen),blocked=count,projected=h.hexdigest()))
        if len(output)%20==0:print('processed',len(output),name,m,'excluded',len(hits),flush=True)
    required={'K2-extended19','K2-unused19','K2-faint19','K2-blocked','south','neid','UVES','NIRPS-current','prime-short','Kepler-resolved','FFI-ridge','prior-TESS','extra-astra-exoplanets/habitable-zone/revisit/allocation.csv.gz','extra-ffi2/metadata/eligible.csv.gz','extra-ttv/eclipse/guard.csv','extra-hires25/priority.csv'}
    if required-{t['name']for t in output}:raise ValueError(required-{t['name']for t in output})
    table=[]
    for j,t in enumerate(a):
        if t['eligible_ffi2']=='True'and not any('ffi2/metadata'in s for s in hits[j]):raise ValueError('ffi ID')
        table.append(dict(source_id=t['source_id'],closest=round(short[j],3),nearest=nearest[j],veto='|'.join(hits[j]),eligible=int(not hits[j]and t['in_temp_range']=='True')))
    write(U/'guard.csv.gz',table);write(U/'sources.csv',output)
    usable=[(q,t)for q,t in zip(table,a)if q['eligible']];print('guard',len(output),len(usable),'G<16',sum(num(t['G'])<16 for q,t in usable),'2min',sum(int(t['n_2m'])>0 for q,t in usable))
if __name__=='__main__':main()
