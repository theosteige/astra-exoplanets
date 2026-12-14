"""Joint adjudication of the two frozen return visits and all 40 comparisons."""
import argparse,math,gzip,json
from pathlib import Path
import numpy as np
import pandas as pd
from return19_controls import draws
from return19_data import CASES,encoded,stage,pin,OUT,sha
from tail19_data import FOLD
from return19_score import prepare,evaluate,summary,deletion,shape,NOMINAL,NSTEP
from tail19_power import LABELS


def variants(data,samples):
    result={}
    for name,kind,zero,position in [('PDC','PDCSAP',False,True),('SAP','SAP',False,True),
                                ('clean','PDCSAP',True,True),('bare','PDCSAP',False,False)]:
        m=prepare(data,kind,strict=zero,adjust=position)
        if m is not None:result[name]=(m,evaluate(m,samples))
    return result


def compare(data,members,samples):
    rows=[];tests=[];null=[];ids=[]
    for row in members.itertuples():
        field=data[row.epic]
        m=prepare(field,'PDCSAP',adjust=True)
        record=dict(epic=row.epic,host=row.host,slot=row.slot,same_channel=row.same_channel)
        if m is None:
            rows.append(dict(**record,eligible=False));continue
        val=evaluate(m,samples)
        eligible=bool(val.usable.mean()>=.50)
        rows.append(dict(**record,eligible=eligible,**summary(m,val)))
        if not eligible:continue
        null.append([val.dip.curve,val.rise.curve]);ids.append(row.epic)
        # Paired injections at preselected posterior samples. Never refit their periods.
        j=(int(row.slot)*83+17)%len(samples)
        c,d,r,depth=samples[j]
        h=shape(field['TIME']-c,d,r)*depth
        for sg in (1,-1):
            x=prepare(field,'PDCSAP',injection=sg*h,adjust=True)
            key=dict(**record,sign=sg,index=j,mid=c,width=d,depth=depth)
            if x is None:
                tests.append(dict(**key,usable=False));continue
            comp=evaluate(x,samples,steps=1)
            direct,opposite=(comp.dip,comp.rise)if sg>0 else(comp.rise,comp.dip)
            tests.append(dict(**key,usable=True,score=direct.value,opposite=opposite.value,
                           z=direct.z,above=bool(direct.value>=math.log(25.)and direct.value-opposite.value>=math.log(10.))))
    return rows,tests,np.array(null).reshape(-1,2,NSTEP),ids


def judge(e,raw,samples,neighbors,null):
    variants_=variants(raw,samples)
    checks={k:summary(*v)for k,v in variants_.items()}
    info=dict(epic=e,methods=checks,comparisons=len(null))
    count=sum(1 for r in neighbors if r['eligible']and r['same_channel'])
    info['same_channel']=count
    enough=(len(null)>=16 and count>=4 and len(checks)==4 and
            checks['PDC']['support']>=.55 and checks['PDC']['sensitive']>=.25 and
            checks['SAP']['support']>=.45 and checks['clean']['support']>=.35)
    phases={k:np.array([v.dip.curve,v.rise.curve])for k,(_,v)in variants_.items()}
    if 'PDC'not in checks or not len(null):
        return dict(**info,outcome='insufficient coverage',gates={'coverage':False}),phases
    u,z=variants_['PDC'];a=checks['PDC']
    idx=int(np.argmax(np.where(z.usable,z.dip.weight,-1.)))
    selected=samples[idx]
    strength=deletion(u,selected)
    cross=deletion(variants_['SAP'][0],selected)if 'SAP'in checks else {}
    both={key:float((1.+np.sum(null[:,j,:]>=a['score']))/(1.+len(null)*NSTEP))
          for j,key in enumerate(('dim','bright'))}
    worst=float(min(1.,2.*max(both.values())))
    info.update(sample=idx,primary_event=strength,sap_event=cross,pool_ranks=both,trial_rank=worst)
    # Repeat at zero shift with the complete discovery mixture as a robustness check.
    posterior=pd.read_csv(FOLD/'power'/f'draws_{e}.csv.gz')[LABELS].to_numpy()
    full=np.column_stack([posterior[:,0]+{246296954:24,245953583:18}[e]*posterior[:,1],posterior[:,2:]])
    check=evaluate(u,full,steps=1)
    info.update(all_draw_score=check.dip.value,all_draw_rise=check.rise.value)
    checks_ok=bool(enough and all(checks[b]['score']>checks[b]['rise']and checks[b]['z']>=1.
                     for b in ('bare','clean'))and check.dip.value>=1.5 and check.dip.value>check.rise.value)
    primary=(a['score']>=math.log(25.)and a['score']-a['rise']>=math.log(10.)and a['z']>=3.2)
    trial=bool(a['phase_rank']<=.025 and worst<.01 and np.max(null[:,0,0])<a['score'])
    event=bool(strength['core']>=2 and strength['z']>=3. and strength['worst']>=1.2 and
               .32<=strength['depth_ratio']<=2.1 and strength['peak_share']<=.80)
    raw_ok=('SAP'in checks and checks['SAP']['score']>0. and checks['SAP']['score']>checks['SAP']['rise'] and
            checks['SAP']['z']>=1.3 and cross['core']>=2 and cross['z']>=1.5 and .24<=cross['depth_ratio']<=2.6)
    gates=dict(coverage=bool(enough),primary=bool(primary),trials=trial,event=event,
               corroboration=bool(raw_ok),stress=checks_ok)
    outcome='recovery'if all(gates.values())else ('miss'if enough else'insufficient coverage')
    return dict(**info,gates=gates,outcome=outcome),phases


def family(roster,data,verbose=False):
    verdicts={};control=[];injections=[];ranking=[]
    for e in CASES:
        samples=draws(e)
        members=roster[(roster.role=='comparison')&(roster.host==e)]
        c,t,z,ids=compare(data,members,samples)
        result,phases=judge(e,data[e],samples,c,z)
        verdicts[str(e)]=result;control+=c;injections+=t
        for epic,values in zip(ids,z):
            for j,(a,b)in enumerate(values.T):ranking.append((e,epic,'PDC',j,a,b))
        for label,m in phases.items():
            for j,(a,b)in enumerate(m.T):ranking.append((e,e,label,j,a,b))
        if verbose:print('Finished registered case',e,flush=True)
    return verdicts,control,injections,ranking


def run(seal,online):
    roster,data,digest=stage(seal,online)
    results,controls,injections,ranks=family(roster,data,True)
    p=OUT/'verdict.json'
    pin(p,encoded(dict(campaign=19,registration=seal,receipts=digest,correction=2,results=results)))
    for k,rows in [('comparisons',controls),('injections',injections),('ranks',ranks)]:
        labels=['host','epic','kind','shift','dim','bright']if k=='ranks'else None
        b=pd.DataFrame(rows,columns=labels).to_csv(index=False,float_format='%.12g',lineterminator='\n').encode()
        if k=='ranks':pin(OUT/(k+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
        else:pin(OUT/(k+'.csv'),b)
    print('SHA-256',sha(p.read_bytes()),flush=True)
    for key,item in results.items():print(key,item['outcome'],item['gates'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('digest');parser.add_argument('--retrieve',action='store_true')
    args=parser.parse_args();run(args.digest,args.retrieve)
