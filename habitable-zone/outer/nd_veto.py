"""Comparisons with previously reported discovery periods. No old test outcomes or phase measurements."""
from nd_static import *
def collect():
    path=ND/'plan/prior_periods.csv'
    if path.exists()or(ND/'allocation.json').exists():raise ValueError('registered')
    allowed='harps_main_id eso_target star_id dace_target main_id CPS carmenes_id star key Target SName target_name star_name spirou_target SimbadName p_rot p_rot_cat P_cand glob_max_P known_p'.split()
    def norm(s):return re.sub('[^A-Z0-9]','',str(s).upper())
    name={norm(z):s for s,v in LOOK.items()for z in [s]+v[-1].split('|')if z}
    science=[Path('../rv_neon/reports')/s for s in ['carmenes_hz_candidates_all.csv','prong2_harps_hz_peaks.csv']]
    for folder in ['rv_coord','rv_infrared']:science+=sorted(Path('../'+folder+'/reports').glob('*peaks*.csv'))
    log=[];out=[]
    for p in science:
        with p.open()as f:hdr=next(csv.reader(f))
        keys=[k for k in allowed if k in hdr]
        a=pc.read_csv(p,read_options=pc.ReadOptions(use_threads=False),convert_options=pc.ConvertOptions(include_columns=keys,column_types={k:'string'for k in keys})).to_pylist()
        w=0
        for x in a:
            sn={name[norm(x[k])]for k in keys if k in allowed[:-5]and norm(x[k])in name}
            if not sn:continue
            if len(sn)!=1:raise ValueError('ambiguous')
            s=next(iter(sn))
            for k in allowed[-5:]:
                if num(x.get(k),0)>0:
                    out.append(dict(star=s,source=p.name,kind=k,P=x[k]));w+=1
        log.append(dict(path=str(p),cols=' '.join(keys),n=len(a),matches=w,projection=sha(json.dumps(a,sort_keys=True).encode())))
    write(path,out);write(ND/'plan/prior_sources.csv',log)
    for s in LOOK:print(s,[(x['kind'],round(num(x['P']),4))for x in out if x['star']==s])
if __name__=='__main__':collect()
