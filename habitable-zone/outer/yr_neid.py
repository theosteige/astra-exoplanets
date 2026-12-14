"""Cluster identifiers, sky positions and aggregate counts only."""
from yr_counts import *
import pyarrow as pa,pyarrow.csv as pc
def run():
    p=Path('../rv_neid/catalog/neidl2_all_clusters.csv')
    cols='cluster_id best_name simbad_neid qobject object_hdr sciobj all_names ra_deg dec_deg n_exp_total n_exp_clean n_nights_clean n_hr_exp n_hr_nights n_he_exp n_he_nights n_hr_seasons'.split()
    q=pc.read_csv(p,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=cols)).to_pylist()
    roster=Path('../rv_neid/protocol/protocol_and_split_lock.json')
    if dig(roster)!='bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6':raise ValueError('source')
    plan=json.loads(roster.read_bytes())
    locked={str(v['cluster_id'])for v in plan['targets']};excluded={str(v['cluster_id'])for v in plan['pre_rv_exclusions']}
    def ident(v):return re.sub('[^A-Z0-9]','',str(v).upper())
    out=[]
    for t in read(YR/'stars.csv'):
        ra=num(t['ra16']);dec=num(t['dec16']);aliases={ident(x)for x in t['aliases'].split('|')+[t['hostname'],t['hd_name'],t['hip_name'],'TIC'+t['tic']]if len(x)>3}
        for r in q:
            pts=[np.hypot((num(r['ra_deg'])-ra)*np.cos(np.deg2rad(dec))*3600.-yr*num(t['pmra'])/1000.,(num(r['dec_deg'])-dec)*3600.-yr*num(t['pmdec'])/1000.)for yr in (-16,0,6,9,11)]
            matched=aliases&{ident(r[x]) for x in cols[1:7]}
            if not matched and not min(pts)<400:continue
            cid=str(r['cluster_id'])
            out.append(dict(host=t['hostname'],dmin=round(min(pts),3),shared=' '.join(sorted(matched)),locked=int(cid in locked),excluded=int(cid in excluded),**r))
            print(t['hostname'],cid,r['best_name'],r['n_exp_total'],r['n_nights_clean'],round(min(pts),3),cid in locked,cid in excluded)
    if out:write(YR/'neid.csv',out)
    jwrite(YR/'neid.json',dict(utc=now(),records=len(q),projected=cols,projectedSHA=sha(json.dumps(q,sort_keys=True,default=str).encode()),locked=sorted(locked),excluded=sorted(excluded),matches=len(out)))
if __name__=='__main__':
    if (YR/'time_lock.json').exists():raise ValueError('frozen')
    pa.set_cpu_count(1);pa.set_io_thread_count(1);run()
