"""Nightly optical/infrared velocities. No retrieval or data beyond approved discovery."""
from jv_fetch import *
from types import SimpleNamespace
DIAG={
 'IR': 'BERV AIRMASS RV_DRIFT WFPDRIFT CCFMFWHM CCFMCONT CCFMBISV TLPEH2O SPEMSNR CCFSNRST'.split(),
 'HN': 'dLw CRX FWHM BIS Halpha'.split(),
 'DR1':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split()}
def scatter(y):
    return 1.4826*np.median(np.abs(y-np.median(y)))
def reduce_nights(obs,inst,arm,pipe):
    counts=Counter();entries=[];diag=DIAG[inst]
    for v in obs:
        if inst=='IR':
            x,r=v
            if 'data'not in x:counts['network']+=1;continue
            u=x['data']
            mid=.5*(num(r['mjd'])+num(r['end']))
            if u['VERSION']!='0.7.295'or u['DPRTYPE']not in ('POLAR_FP','OBJ_FP'):counts['version']+=1;continue
            accepted={'GL436','GJ436'}if arm=='ctrl'else {'GL1151','GJ1151'}
            if any(u[k].upper().replace(' ','')not in accepted for k in ['OBJECT','DRSOBJN']):counts['label']+=1;continue
            t=num(u['BJD']);night=int(r['night'])
            if not abs(num(u['MJDMID'])-mid)<.0035 or not abs(t-2400000.5-mid)<.012:counts['timing']+=1;continue
            if np.min(abs(np.array([num(z['bjd']) for z in read(JV/'withheld.csv')])-t))<=1.01:raise ValueError('near later test')
            e=num(u['MKT_AERV']);y=num(u['MKT_ARV']);drift=num(u['RV_DRIFT'])*1000.
            if pipe=='ccf':y=num(u['RV_CORR'])*1000.
            elif pipe=='raw':pass
            else:y+=drift*(-1. if pipe=='minus'else 1.)
        else:
            u=v
            if inst=='DR1':
                t=num(v['bjd']);key='rv'if pipe=='raw'else 'a_rv';y=num(v[key]);e=num(v['err_'+key])
            else:t=num(v['BJD']);y=num(v['RV']);e=num(v['e_RV'])
            night=math.floor(t)
        if not np.isfinite(y+e+t)or abs(y)>5.e5 or e<=0:counts['quality']+=1;continue
        entries.append(dict(t=t,y=y,e=max(e,1. if inst=='IR'else .25),night=night,act=[num(u[k])for k in diag]))
    if not entries:raise ValueError('empty arm '+arm+' '+str(counts))
    raw_y=np.array([u['y']for u in entries]);m=np.median(raw_y);w=max(40. if inst=='IR'else 25.,5.*scatter(raw_y))
    good=[u for u in entries if abs(u['y']-m)<=w]
    counts['outlier']=len(entries)-len(good);nightly=[]
    for night in sorted({v['night']for v in good}):
        a=[v for v in good if v['night']==night];t,y,e=np.array([[v[k]for v in a]for k in ('t','y','e')])
        iv=e**-2;wt=iv/iv.sum()
        if pipe=='equal':wt[:]=1./len(wt)
        value=y@wt
        sigma=math.sqrt(max(1./sum(iv),float((y-value)**2@wt)*(wt@wt))+(2. if inst=='IR'else .4)**2)
        d=np.array([np.nanmedian(r)if np.any(np.isfinite(r))else np.nan for r in np.array([v['act']for v in a]).T])
        nightly.append(dict(arm=arm,pipe=pipe,night=night,t=t@wt,y=value,err=sigma,n=len(a),**dict(zip(diag,d))))
    return nightly,dict(arm=arm,pipe=pipe,total=len(obs),accepted=len(good),nights=len(nightly),median_unc=np.median([v['err']for v in nightly]),
                       rejected=json.dumps(dict(counts),sort_keys=True),median=np.median([v['y']for v in nightly]),scatter=scatter(np.array([v['y']for v in nightly])))
def nightly(data):
    dr,hn,h,idx=data
    obs={'HN':hn,'DR1':dr,'IR':[(r,idx[r['key']])for r in h if r['star']==LABEL],'ctrl':[(r,idx[r['key']])for r in h if r['star']=='Gl436']}
    tables={};stats=[]
    for key,rows in obs.items():
        inst='IR'if key=='ctrl'else key
        pipes={'IR':'primary raw minus ccf equal','DR1':'primary raw equal','HN':'primary equal'}[inst].split()
        for pipe in pipes:
            try:q,rate=reduce_nights(rows,inst,key,pipe)
            except ValueError as exc:
                if pipe=='primary' or not str(exc).startswith('empty arm'):raise
                continue
            tables[key,pipe]=q;stats.append(rate)
    return tables,stats
def packed(rows):
    t,y,e=np.asarray([[x[k]for x in rows]for k in ['t','y','err']])
    acts={k:np.array([x[k]for x in rows])for k in rows[0]if k not in 'arm pipe night t y err n'.split()}
    return SimpleNamespace(name=rows[0]['arm'],t=t,y=y-np.median(y),e=e,act=acts)
def clipped(s,keep):
    return SimpleNamespace(name=s.name,t=s.t[keep],y=s.y[keep],e=s.e[keep],act={k:v[keep]for k,v in s.act.items()})
def old687():
    out={}
    rows=read('g687/nightly.csv.gz')
    for key in ['CARMENES','SPIRou']:
        a=[r for r in rows if r['inst']==key]
        out[key]=packed([dict(arm=key,t=num(r['bjd']),y=num(r['rv']),err=np.hypot(num(r['err']),2. if key=='SPIRou'else .4))for r in a])
    return out
