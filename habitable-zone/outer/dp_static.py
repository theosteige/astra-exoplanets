"""Static discovery summaries only. No exposure epochs, no fitted phases and no test results."""
from nv_base import *
import pyarrow as pa,pyarrow.csv as ac,pyarrow.parquet as pq,shutil
from scipy.spatial import cKDTree
pa.set_cpu_count(1);pa.set_io_thread_count(1)
DP=Path('dpairs')
SRC={
'a':('coord','prongA_discovery_peaks','H','harps_main_id','ra_deg dec_deg'),
'b':('coord','prongB_espresso_ep1_peaks','E','star_id','ra_deg dec_deg'),
'c1':('coord','prongC1_carmenes_gp_peaks','C','star','ra dec'),
'c2':('coord','prongC2_harpn_ep1_peaks','N','key','ra_deg dec_deg'),
'd':('coord','prongD_hades_ep1_peaks','N','Target','ra dec'),
'e':('coord','prongE_espresso_ext_ep1_peaks','E','star_id','ra_deg dec_deg'),
'f':('coord','prongF_cls_ep1_peaks','L','SimbadName','ra_deg dec_deg'),
'g':('coord','prongG_harps_ep1_peaks','H','main_id','ra_deg dec_deg'),
'neonc':('neon','carmenes_hz_candidates_all','C','star','ra dec'),
'neonh':('neon','prong2_harps_hz_peaks','H','main_id','ra_deg dec_deg'),
'irc':('infrared','prong2_carmenes_gp_hz_peaks_spirou_pool','C','spirou_target',''),
'ir':('infrared','prong2b_spirou_ep1_peaks','S','target_name','')}
ARMS={'H':'HARPS including RVBank','N':'HARPS-N including HADES','E':'ESPRESSO','L':'CLS any instrument including Keck and APF','C':'CARMENES','S':'SPIRou','D':'NEID'}
def project(path,keys):
    if type(keys)==str:keys=keys.split()
    if 'neid/results' in str(path):
        assert path.name=='ep1_hz_candidates_all.csv'and keys==['cluster_id','best_name','P_cand_d']
    if path.suffix in ('.csv','.gz'):
        d=ac.read_csv(path,read_options=ac.ReadOptions(use_threads=False),convert_options=ac.ConvertOptions(column_types={k:pa.string()for k in keys},include_columns=keys,strings_can_be_null=False))
    else:d=pq.read_table(path,columns=keys,use_threads=False)
    a=d.to_pylist()
    k=str(path).replace(str(H),'PREVIOUS')if H else str(path)
    log[k]=dict(fields=keys,count=len(a),projected_sha=sha(json.dumps(a,separators=(',',':')).encode()))
    return a
def key(s):return re.sub('[^a-z0-9+]','',str(s).strip().lower())
def sky(ra,dec):
    x,y=np.radians(ra),np.radians(dec)
    return np.stack([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)],-1)
log={}
def acquire():
    n=DP/'audit.json'
    if n.exists()or shutil.disk_usage('.').free<10*1024**3:raise ValueError('sealed/space')
    hosts={};peaks=[]
    def enter(tag,label,ra,dec,arm,p,m='',known='',flags='',qual='',tic='',gid='',alias=''):
        if not np.isfinite([num(ra),num(dec),num(p)]).all()or not num(p)>0:raise ValueError((tag,label))
        full=(tag,label.strip(),str(ra),str(dec),tic,gid,alias)
        if full not in hosts:hosts[full]='P%04d'%(len(hosts)+1)
        peaks.append(dict(link=hosts[full],survey=tag,arm=arm,period=p,m=m,known=known,flag=flags,quality=qual))
    a=project(Path('../rv_infrared/reports/prong2_spirou_mdwarf_metadata_pool.csv'),'target_name target_norm ra_deg dec_deg carmenes_id')
    ir={key(x['target_name']):x for x in a};assert len(ir)==len(a)
    for tag,(group,path,arm,name,co) in SRC.items():
        f=Path('../rv_'+group,'reports',path+'.csv')
        k=[name,'P_cand','msini_me']+co.split()
        if tag not in ('ir','irc'):k+=['known_flag','alias_flag']if tag!='neonh'else ['known_flag']
        if arm=='C':k+=['carmenes_id']
        for r in project(f,k):
            if co:ra,dec=[r[w]for w in co.split()]
            else:
                q=ir[key(r[name])];ra,dec=q['ra_deg'],q['dec_deg']
                if tag=='irc' and r['carmenes_id']!=q['carmenes_id']:
                    if (r[name],r['carmenes_id'],q['carmenes_id'])!=('Gl617B','J16167+672S','J16167+672N'):raise ValueError(name)
                    r['alias_flag']='quarantine-S-N-conflict'
            enter(tag,r[name],ra,dec,arm,r['P_cand'],r['msini_me'],r.get('known_flag',''),r.get('alias_flag',''),'unit-risk'if tag=='neonh'else'',alias=r.get('carmenes_id',''))
    d=project(Path('../rv_neid/results/ep1_hz_candidates_all.csv'),'cluster_id best_name P_cand_d')
    ix={x['cluster_id']:x for x in project(Path('../rv_neid/catalog/neidl2_all_clusters.csv'),'cluster_id best_name ra_deg dec_deg')}
    for s in d:
        x=ix[s['cluster_id']];assert x['best_name']==s['best_name']
        enter('neid',x['best_name'],x['ra_deg'],x['dec_deg'],'D',s['P_cand_d'],alias='N'+s['cluster_id'])
    v=project(H/'results/rv_targets.csv','tic source_id ra16 dec16 hn cn harps_name cls_CPS')
    stars={x['tic']:x for x in v};assert len(stars)==len(v)
    for name,tag in [('signals','prev'),('signals_bank','bank')]:
        q=project(H/'results/rv_search'/(name+'.parquet'),'tic p msini good prior_dist side_dist ll')
        for r in q:
            tic=str(r['tic']);t=stars[tic]
            arm='H' if tag=='bank'else('H'if num(t['hn'])>0 else'')+('L'if num(t['cn'])>0 else'')
            if not arm or not t['source_id'].isdigit():raise ValueError('historical label')
            enter(tag,t['harps_name']if 'H'in arm else t['cls_CPS'],t['ra16'],t['dec16'],arm,r['p'],round(num(r['msini']),5),'legacy_prior'if num(r['prior_dist'])<=1.75 else'','legacy_side'if num(r['side_dist'])<=1.75 else'',('good'if r['good']else'other')+'|'+str(round(num(r['ll']),4)),tic,t['source_id'])
    g=H.parent/'data/derived/gcns.parquet';h=H/'data/index/local.parquet'
    fields='source_id ra dec parallax pmra pmdec name_2mass'.split()
    catalog=pq.read_table(g,columns=fields,use_threads=False)
    assert pa.types.is_int64(catalog.schema.field('source_id').type)
    ra,dc,up,vp=[catalog[k].to_numpy().astype(float)for k in ('ra','dec','pmra','pmdec')]
    valid=np.flatnonzero(np.isfinite(ra+dc+up+vp));tree=cKDTree(sky(ra[valid],dc[valid]))
    coord=sky(np.array([float(x[2])for x in hosts]),np.array([float(x[3])for x in hosts]))
    sub=tree.query_ball_point(coord,330/206264.806247)
    ids=sorted(set(int(valid[j])for line in sub for j in line))
    cats=catalog.take(pa.array(ids)).to_pylist()
    z=pq.read_table(h,columns=['source_id','tic'],filters=[('source_id','in',[r['source_id']for r in cats])],use_threads=False)
    by=defaultdict(set)
    for t in z.to_pylist():by[str(t['source_id'])].add(str(t['tic']))
    gcns=[dict(**x,tics='|'.join(sorted(by[str(x['source_id'])])))for x in cats]
    log['gcns']=dict(gcns=dig(g),index=dig(h),fields=fields,rows=len(gcns))
    out=[dict(link=link,survey=t[0],name=t[1],ra=t[2],dec=t[3],tic=t[4],gid=t[5],alias=t[6])for t,link in hosts.items()]
    for f,rows in [('stars.csv',out),('catalog.csv.gz',gcns),('peaks.csv.gz',peaks)]:
        if (DP/f).exists():raise ValueError('existing')
        write(DP/f,rows)
    jwrite(n,dict(utc=now(),scope='Discovery metadata only. No epoch velocities or held-out scores.',arms=ARMS,inputs=log,outputs={f:dig(DP/f)for f in ['stars.csv','catalog.csv.gz','peaks.csv.gz']}))
    print(len(peaks),len(out),len(gcns),Counter(r['survey']for r in out))
if __name__=='__main__':acquire()
