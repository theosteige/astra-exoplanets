"""Fixed date and ID projections. No measurement fields and no arbitrary URLs."""
from xm_reg import *
import argparse,pyarrow as pa,pyarrow.parquet as pq,pyarrow.csv as pacsv
from nv_meta import BASE
TL=XM/'time_lock.json';CAL=XM/'dates'
EL='212577c97659ea4e04bf00b2f2570b01f5212464670670c1dd0848be3027baab'
N1='bf789d041a9427563d5a2d3acaec13092734a32b61fbde612b5c73b9be35d4b6'
N2='ad3db3e7fbab85e87b116145bb5fd8122069395feb2b975149a052e4ccd0a32d'
NEID='rv_neid/data/{era}/cl0601_UCAC4_780_025091_{era}.csv'
CAR={'GJ 3512':'J08413+594','GJ 9773':'J22125+085','GJ 463':'J12230+640','TOI-1266':'J13119+658'}
VIZ=[
 ('g12o','Gliese 12','J/MNRAS/545/F1703/rv-ha',326,'Inst','combined'),
 ('g12m','Gliese 12','J/AJ/170/335/tablea1',101,'Arm','MAROON-X'),
 ('x3512','GJ 3512','J/A+A/700/A242/tablea1',485,'Inst','combined'),
 ('x9773','GJ 9773','J/A+A/700/A242/tablea4',269,'Inst','combined'),
 ('x463','GJ 463','J/A+A/700/A242/tablea3',306,'Inst','combined'),
 ('t1266','TOI-1266','J/AJ/169/109/fig2',126,'Arm','MAROON-X'),
 ('l3154','LHS 3154','J/other/Sci/382.1031/tables1',67,'','HPF'),
 ('l3154i','LHS 3154','J/other/Sci/382.1031/tables2',67,'','HPF')]
def requests_only():
    pubs=[]
    for i,name,path,n,flag,inst in VIZ:
        fields='recno,BJD'+(','+flag if flag else'')
        params={'-source':path,'-out':fields,'-out.max':str(n+1)}
        pubs.append(dict(id=i,host=name,flag=flag,instrument=inst,expected=n,base=BASE,params=params))
    loc=[]
    def spec(tag,path,fields,where,expected):
        loc.append(dict(id=tag,path=path,columns=fields.split(),where=where,expected=expected))
    spec('dr1','rv_neon/data/carmenes_rvs.parquet','object bjd',{'object':list(CAR.values())},458)
    spec('eso','rv_coord/data/eso_p3_espresso_meta.parquet','target_name s_ra s_dec t_min t_exptime obs_publisher_did',{'target_name':['G 32-5']},35)
    spec('e1','rv_coord/data/prongE_ep1_only/G_32_5_esop3_ep1.csv','dp_id instrument object ra dec bjd',{'object':['G 32-5']},17)
    spec('har','legacy/data/rv/harps.parquet','main_id_simbad adp_dpid tel_targ_alpha tel_targ_delta drs_bjd mjd_obs',{'main_id_simbad':['G  32-5','G 32-5','Wolf 1014']},11)
    spec('bank','legacy/data/rv/rvbank2/table4.parquet','Target recno RAJ2000 DEJ2000 BJD',{'Target':['GJ12','HIP109638']},11)
    for era,n in [('ep1',86),('ep2',30)]:
        spec('neid_'+era,NEID.format(era=era),'cluster_id cntr l2filename obsmjd bjd_tdb',{'cluster_id':['601']},n)
    return dict(public=pubs,local=loc)
def auth(code):
    if TL.is_symlink()or dig(TL)!=code:raise ValueError('timing manifest')
    m=json.loads(TL.read_text())
    for k,v in m['files'].items():
        f=Path(k)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=v:raise ValueError('timing input '+k)
    if m['requests']!=requests_only():raise ValueError('selector mismatch')
    if sum(r['expected']for r in m['requests']['public'])!=1747:raise ValueError('public total')
    return m['requests']
def parse(r,b):
    fields=r['params']['-out'].split(',')
    lines=[z for z in b.decode('utf8',errors='replace').splitlines() if z.strip() and not z.startswith('#')]
    if len(lines)<3 or lines[0].split('\t')!=fields:raise ValueError('projection')
    j=next((i for i,y in enumerate(lines)if re.fullmatch(r'[\s-]+',y)),None)
    if j is None:raise ValueError('separator')
    rows=[]
    for t in lines[j+1:]:
        v=[y.strip()for y in t.split('\t')]
        if len(v)!=len(fields):raise ValueError('schema')
        q=dict(zip(fields,v))
        if not q['recno'].isdigit() or not 2450000<num(q['BJD'])<2462000:raise ValueError('time base or record number')
        if r['flag']and not re.fullmatch(r'[a-zA-Z0-9_+ ./()\-]{1,40}',q[r['flag']]):raise ValueError('facility')
        rows.append(q)
    if len(rows)!=r['expected']or len({x['recno']for x in rows})!=len(rows):raise ValueError('count')
    return rows
def retrieve(code):
    pub=auth(code)['public'];CAL.mkdir(exist_ok=True)
    for r in pub:
        dest=CAL/(r['id']+'.csv');note=dest.with_suffix('.json')
        if note.exists():
            m=json.loads(note.read_text())
            if m.get('seal')!=code or ('output'in m and m['output']!=dig(dest)):raise ValueError('old result')
            continue
        if dest.exists():raise ValueError('old file')
        log=[];out={'id':r['id'],'seal':code,'attempts':log}
        for k in range(3):
            d,b=get(r['base'],r['params'],50)
            log.append(d)
            if d.get('status')==429:
                out['error']='rate limit';jwrite(note,out);raise RuntimeError('cooldown')
            if d.get('status')==200 and b.startswith(b'#'):break
            if k<2:time.sleep(4+4*k)
        try:
            if d.get('status')!=200:raise RuntimeError('response')
            rows=parse(r,b);write(dest,rows)
            out.update(n=len(rows),output=dig(dest),labels=Counter(v.get(r['flag'],r['instrument'])for v in rows))
        except (ValueError,RuntimeError)as e:out['error']=str(e)[:41]
        jwrite(note,out)
        print(r['id'],out.get('n',0),out.get('labels'),out.get('error',''),flush=True)
        time.sleep(1.45)
def prev(code):
    loc=auth(code)['local'];CAL.mkdir(exist_ok=True)
    source=Path('..');pa.set_cpu_count(1);pa.set_io_thread_count(1)
    p1=source/'rv_neid/protocol/protocol_and_split_lock.json';p2=source/'rv_neid/protocol/frozen_predictions_ep1.json';p3=source/'rv_coord/locks/prongE_espresso_ext_lock.json'
    if [dig(v)for v in [p1,p2,p3]]!=[N1,N2,EL]:raise ValueError('predecessor seals')
    neid=next(v for v in json.loads(p1.read_bytes())['targets']if v['cluster_id']==601)
    if neid['role']!='POSITIVE_CONTROL'or neid['nea_hostname']!='TOI-1266':raise ValueError('role')
    for r in loc:
        dest=CAL/(r['id']+'.csv');note=dest.with_suffix('.json')
        if note.exists():
            m=json.loads(note.read_text())
            if m.get('seal')!=code or m.get('output')!=dig(dest):raise ValueError('old read')
            continue
        if dest.exists():raise ValueError('old output')
        path=r['path'];root=source
        if path.startswith('legacy/'):
            if not H:raise RuntimeError('archive root required')
            root=H;path=path.split('/',1)[1]
        f=root/path;keys=r['columns'];field,values=next(iter(r['where'].items()))
        if f.is_symlink()or not f.resolve().is_relative_to(root.resolve()):raise ValueError('source')
        if f.suffix=='.parquet':
            a=pq.read_table(f,columns=keys,filters=[(field,'in',values)],use_threads=False).to_pylist()
        else:
            a=pacsv.read_csv(f,read_options=pacsv.ReadOptions(use_threads=False),convert_options=pacsv.ConvertOptions(include_columns=keys,column_types={k:'string'for k in keys})).to_pylist()
        if any(list(x)!=keys or str(x[field])not in values for x in a):raise ValueError('unexpected projection')
        if r['id'].startswith('neid_'):
            era=r['id'].split('_')[1]
            for key,seal in [('cntr','cntr_ids'),('l2filename','l2filenames')]:
                known=sorted(str(z)for z in neid[era+'_'+seal])
                if sorted(str(z[key])for z in a)!=known:raise ValueError('NEID keys')
        if len(a)!=r['expected']:raise ValueError('local count '+r['id']+' '+str(len(a)))
        write(dest,a)
        jwrite(note,dict(utc=now(),seal=code,id=r['id'],n=len(a),output=dig(dest)))
        print(r['id'],len(a),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['verify','local','public']);p.add_argument('seal');opts=p.parse_args()
    a=auth(opts.seal);print('registered',len(a['public']),len(a['local']),sum(t['expected'] for t in a['public']),sum(t['expected'] for t in a['local']),flush=True)
    if opts.mode=='public':retrieve(opts.seal)
    if opts.mode=='local':prev(opts.seal)
