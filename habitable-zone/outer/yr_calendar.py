"""Calendar overlap, distinct identities and proposed roles. All inputs are timestamp or catalog projections."""
from yr_mask import *
def prior(d):
    h=defaultdict(list);prior=defaultdict(lambda:defaultdict(list))
    def hist(name,kind,ts):
        a=list(ts)
        if not a or min(a)<2430000 or max(a)>2462000:raise ValueError('time bounds')
        prior[name][kind]+=a;h[name]+=a
    for star,obj in CAR.items():hist(star,'DR1',(jd(v['bjd'])for v in d['dr1']if v['object']==obj))
    hist(A,'DR1-copy',(jd(r['BJD'])for r in d['cab']))
    hist(G,'HADES',(jd(v['BJD'])for v in d['hades']))
    for k,who in [('gl625',G),('147379a',A),('147379b',A)]:
        hist(who,'HIRES-'+k,(jd(v['BJD'])for v in d['cls']if v['CPS']==k))
    hist(S,'HA-bank',(jd(r['BJD'])for r in d['bank']))
    hist(S,'HA-dr',(jd(r['drs_bjd'])for r in d['har']))
    for nm in ['CARMENES','HARPS','HIRES']:
        hist(S,'wolf6-'+nm,(jd(x['BJD'])for x in d['wolf6']if x['Inst'].startswith(nm)))
    hist(S,'HIRES-new',(jd(r['BJD'])for r in d['wolf7']))
    for k,names in [('p3har',{'GJ406':S,'Gl406':S,'Wolf359':S,'TOI-732':L}),('p3es',{'G 162-44':L,'TOI-1468':F,'TOI-521':T}),('dace',{'G 162-44':L,'LSPM J0106+1913':F})]:
        for name in sorted(set(names.values())):
            hist(name,k,(2400000.5+num(x.get('t_min',x.get('obs_start_mjd')))+num(x.get('t_exptime'),0)/172800. for x in d[k]if names[x['target_name']]==name))
    return h,prior
def labels(d):
    q={r['cntr']:int(r['cluster_id'])for r in d['clusters']}
    if len(set(q))!=28 or set(q)!={r['cntr']for r in d['neid']}or len(set(r['l2filename']for r in d['neid']))!=28:raise ValueError('NEID projection')
    return {k:[r for r in d['neid']if q[r['cntr']]==j]for k,j in [(G,723),(F,48)]}
def pairwise(d,old):
    m=labels(d);out=[]
    def add(label,a,b):
        r=overlaps(label,list(a),list(b));out.append(r)
    def obs(tag,name='',off=0.):
        return np.asarray([num(v['BJD'])+off for v in d[tag]if name in (v.get('Inst')or v.get('Arm')or'')])
    add('A previous DR1 vs vetting',old[A]['DR1'],old[A]['DR1-copy'])
    add('G HADES ep1+ep2 vs dates',[jd(v['bjd'])for k in ('had1','had2')for v in d[k]],old[G]['HADES'])
    add('G HADES vs LOFAR',obs('lofar','HARPSN'),old[G]['HADES'])
    add('G HIRES vs LOFAR',obs('lofar','HIRES'),old[G]['HIRES-gl625'])
    add('G NEID vs LOFAR',obs('lofar','NEID'),[num(v['obsmjd'])+2400000.5+num(v['exptime'])/172800. for v in m[G]])
    for star,key,inst in [(G,'lofar','CARMENES'),(F,'t1468c',''),(S,'wolf6','CARMENES'),(L,'ltt','CARMENES'),(B,'t1685','CARMENES')]:
        add(star+' published vs DR1',obs(key,inst),old[star]['DR1'])
    for a,b in [('HARPN','HARPS-N'),('HARPS','HARPS')]:
        first=[num(v['BJD'])for v in d['ltt']if v['Inst']==a];second=[num(v['BJD'])+2457000. for v in d['ltt2']if v['Inst']==b]
        add('LTT '+a+' two editions',first,second)
    add('LTT P3 HARPS identities',obs('ltt','HARPS'),old[L]['p3har'])
    for name in [L,F]:add(name+' P3 ESPRESSO vs DACE',old[name]['p3es'],old[name]['dace'])
    for k in ['HA-dr','HA-bank','p3har']:add('Wolf 359 HARPS vs '+k,obs('wolf6','HARPS'),old[S][k])
    add('Wolf 359 HIRES vs t6',obs('wolf7'),obs('wolf6','HIRES'))
    for side in ['red','blue']:add('Wolf 359 MX '+side+' vs t6',obs('wolf8',side),obs('wolf6',side))
    for tag,c in [('wolf8','red'),('t1468m','Red')]:add(tag+' arm pairs',obs(tag,c),obs(tag,'blue'if c=='red'else'Blue'))
    return out
def masks(d):
    m,ids=default_masks()
    for x in read('joint725/aux_geometry.csv.gz'):
        if x['use']=='1':m['SP']['D-QA'].add(int(x['night']))
    for x in read('joint725/dr.csv'):
        if x['use']=='1':m['VIS']['D-QA'].add(int(jd(x['bjd'])-2400000.))
    for x in read('joint1151/withheld.csv'):m['VIS']['R-JV'].add(int(jd(x['bjd'])-2400000.))
    for x in d['south']:
        t=int(num(x['t_min'])-.5)
        if int(x['night'])!=t+1:raise ValueError('Chile night ID')
        ids['NR'].add(x['dp_id']);m['NR']['R-south'].add(t)
    for k in ['J01048-181','J14342-125','J16554-083N']:
        for x in d[k]:ids['NR'].add(x['dp_id']);m['NR']['R-neon'].add(int(jd(x['bjd'])-2400001.))
    return m,ids
def instrument_masks(m,inst,n):
    alltags=[tag for tag,days in m[inst].items()if n in days]
    return sorted(alltags)
def facility(d,m,ids):
    sample={r['hostname']:r for r in read(YR/'priority.csv')};out=[]
    for k,star,inst in [('gl406',S,'SP'),('nr406',S,'NR'),('nr732',L,'NR'),('neidG',G,'NEID'),('neidF',F,'NEID')]:
        host=sample[star]
        obs=labels(d)[star]if inst=='NEID'else d[k]
        for z in obs:
            if inst=='SP':
                key=sj.product(z['uri']);a,b=num(z['mjd_start']),num(z['mjd_end']);ra,dec=num(z['ra']),num(z['dec']);night=int(a)
                if night!=int(b)or z['product_id']!=key+'v':raise ValueError('CFHT')
            elif inst=='NR':
                key=z['dp_id'];a,b=num(z['t_min']),num(z['t_max']);ra,dec=num(z['s_ra']),num(z['s_dec']);night=int(a-.5)
                if z['obs_publisher_did'].split('?')[-1]!=key or '_S1D_FINAL_A.'not in z['obs_creator_did']or not 59945<=a<60676:raise ValueError('NIRPS')
            else:
                key=z['cntr'];a=num(z['obsmjd']);b=a+num(z['exptime'])/86400.;ra,dec=num(z['qrad']),num(z['qdecd']);night=int(a)
            t=(a+b)/2.;epoch=2000.+(t-51544.5)/365.25
            if not 57000<a<=b<a+.25:raise ValueError('timing')
            sep=[float(sj.angle(host,ra,dec,yr))for yr in [2000.,2016.,epoch]]
            if key in ids[inst]:raise ValueError('product collision '+k)
            tags=instrument_masks(m,inst,night);reserved=any(u.startswith('R')for u in tags)
            out.append(dict(host=star,key=key,tag=k,inst=inst,night=night,jd=t+2400000.5,epoch=epoch,sep00=sep[0],sep16=sep[1],sepObs=sep[2],id_known=0,pos=int(min(sep)<40 and sep[2]<40),protected=int(reserved),reuse=int(bool(tags)),masks=' '.join(tags)))
    if len({r['key']for r in out})!=len(out):raise ValueError('repeat ID')
    return out
def report():
    d=load();previous,old=prior(d);pair=pairwise(d,old);m,ids=masks(d);cards=facility(d,m,ids)
    MASK.mkdir(exist_ok=True);save('pairs.csv',pair);save('facilities.csv.gz',cards)
    for k in sorted({r['tag']for r in cards}):
        q=[r for r in cards if r['tag']==k]
        print(k,len(q),len({r['night']for r in q}),sum(r['pos']for r in q),len({r['night']for r in q if not r['protected']}),round(max(r['sepObs']for r in q),3))
    for r in pair:print(r['pair'],r['n1'],r['n2'],r['within002'],r['within102'],r['distinct'])
if __name__=='__main__':report()
