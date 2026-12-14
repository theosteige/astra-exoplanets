"""Static overlap audit for the sparse-coverage inner-host supplementary geometry census."""
from gx_guard import *
from ih_catalog import Y as START
Y=Path('sparsehosts')
from hx_audit import NAMES,POSNS
from sp_positions import move
EPOCHS=[1997,2000,2008,2016,2018,2020,2023,2025,2027,2028]
OMIT={'../ffi/cohort.csv','extra-ffi/cohort.csv','extra-ttv/horizons/stars.csv.gz'}
def additional():
    files=['innerhosts/identity.csv','../ttv/elongated/design.csv','../ttv/ffi_footprint.csv','../ttv/ngts/mirror/all_guard.csv','../ttv/gap/proposal.csv','../ttv/opal/metadata.csv',
       '../astra-exoplanets/habitable-zone/frontier/stars.csv.gz','gaiaultra/directions.csv.gz','trappists/stars.csv','ultrafaint/roster.csv',
       'latecool/roles.csv','infr/observed.csv','kbridge/eligible.csv','target_list.csv','giant/stars.csv','tx/stars.csv','community/stars.csv',
       '../survey/footprint.csv.gz','../survey/hybrid_v0/stars.csv.gz','../survey/hybrid/stars.csv.gz','../survey/controls.csv','cheops/tess.csv']
    for q in files:
        p=Path(q)
        if not p.exists():
            if 'hybrid_v0'in q:continue
            raise FileNotFoundError(q)
        fields=[key for key in NAMES+POSNS+['tier']if key in columns(p)]
        yield 'new-'+q,(t for t in fieldlist(p,fields)if t.get('tier')!='check')
    yield 'K2-relay',[dict(ra=t['ra00'],dec=t['dec00'],tic=t['tid'],source_id=t['Gaia'],pmra=t['pmra'],pmdec=t['pmdec'])for t in read('../k2/tmp/relay/static.csv')if t['epic']in ('212744106','212817431')]
    yield 'KIC-5615394',[dict(ra=290.3675443,dec=40.8013852,tic=122441907)]
    for sub in ('lc','prep','sparse','tpf','dv','focused','manifests'):
        k=H/'data'/sub
        yield 'prior-file-'+sub,({'tic':tic}for tic in sorted({x.name.split('.')[0]for x in k.iterdir()if x.name.split('.')[0].isdigit()}))
def scope(tag):
    if tag in ['IR-SPIRou-lock','IR-registered','south','neid','SPIRou-current','IR-CARMENES-only','NIRPS-current','UVES','co','rv-forecasts','prev-RV-pool','prev-RV-dace','prior-stars','extra-hires25/priority.csv']or tag.startswith(('coord-','../rv_neon/','cheops/rv','pfs/','kpf/','north/','quiet/')):return 'RV-separate'
    if tag in ['prior-TESS','mearth/active.csv.gz','extra-ffi2/metadata/eligible.csv.gz']:return 'inspect-inventory'
    return 'guard'
def run():
    if (Y/'allocation.json').exists():raise ValueError('sealed')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    Y.mkdir(exist_ok=True)
    a=[r for r in read(START/'hosts.csv.gz')if int(r['n'])<3 and not r['direct']and (num(r['st_rad'])<=.48 or (num(r['st_rad'])<=.64 and num(r['sy_tmag'])<11.75))]
    if len(a)!=15:raise ValueError('roster')
    alias=[labels_only(t)|{idstring(t[k])for k in ('hostname','hd_name','hip_name')if t[k]not in ('nan','')}for t in a]
    xyz=np.vstack([[move(num(t['ra']),num(t['dec']),num(t['sy_pmra'],0.),num(t['sy_pmdec'],0.),yr+2016.-anchor)for t in a]for anchor in [2000.,2016.]for yr in EPOCHS])
    if not np.isfinite(xyz).all():raise ValueError('positions')
    seen=[];hits=[]
    def intersect(name,rows):
        label=set();points=[];n=0;h=hashlib.sha256()
        for x in rows:
            n+=1;tags=labels_only(x);p=coords(x);q=track(x,p)if p is not None else []
            h.update(json.dumps([sorted(tags),[z.tolist()for z in q]]).encode())
            label|=tags;points.extend(q)
        gap=cKDTree(points).query(xyz)[0].reshape(-1,len(a)).min(axis=0)*206264.80625 if points else np.full(len(a),np.inf)
        count=0
        for j,t in enumerate(a):
            shared=alias[j]&label
            if not shared and gap[j]>400:continue
            hits.append(dict(tic=t['tic'],hostname=t['hostname'],source=name,purpose=scope(name),angle=round(gap[j],5)if np.isfinite(gap[j])else'',aliases=' '.join(sorted(shared))));count+=1
        seen.append(dict(source=name,n=n,locations=len(points),matches=count,purpose=scope(name),sha256=h.hexdigest()))
    for k,rows in programmes():
        if k not in OMIT:intersect(k,rows)
    for k,rows in additional():intersect(k,rows)
    if not {'K2-imaged','K2-drift','K2-singlefold','south','neid','K2-blocked','K2-latek','FFI-ridge','prior-file-prep','new-../ttv/ffi_footprint.csv'}<={x['source']for x in seen}:raise ValueError('fields')
    write(Y/'intersections.csv.gz',hits);write(Y/'sources.csv',seen)
    final=[]
    for t in a:
        matches=[q for q in hits if q['tic']==t['tic']]
        def kind(k):return '|'.join(q['source']for q in matches if q['purpose']==k)
        final.append(dict(t,guard=kind('guard'),inventory=kind('inspect-inventory'),rv=kind('RV-separate')))
    write(Y/'comparison.csv.gz',final)
    print('hosts',len(a),'banks',len(seen),'TESS clear',sum(not r['guard']for r in final))
    for r in final:
        print(r['hostname'],r['tic'],r['n'],'G',r['guard'][:55],'M',r['inventory'][:60],'RV',r['rv'][:80])
if __name__=='__main__':run()
