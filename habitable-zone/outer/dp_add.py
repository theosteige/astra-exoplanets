"""Add previously inspected discovery period summaries only, with conservative facility masks."""
from dp_match import *
def go(save=False):
    s,c,p=read_sources();bygid=defaultdict(set)
    for x in c:bygid[x['source_id']].add(x['source_id'])
    own=[];extra=[];labels={};mask=dict(ARMS,I='IRD',K='KPF',O='SOPHIE',R='NIRPS',P='HPF',M='MAROON-X')
    def use(tag,table,which,ident,target,feature,arm,period='P',mass='msini',code='source_id'):
        lab=project(Path(ident),[target,code])
        names={a[target]:a[code].split()[-1]for a in lab if a[code]}
        cols=[period]+([which]if which else[])+([mass]if mass else[])
        for row in project(Path(table),cols):
            j=row.get(which,'');value=feature(j)if callable(feature)else feature
            axes=arm(j)if callable(arm)else arm
            if not set(axes)<=set(mask):raise ValueError(axes)
            gid=names[value]
            assert gid.isdigit() and 10**13<int(gid)<10**19
            sk=(tag,value,gid)
            if sk not in labels:labels[sk]='O%03d'%(1+len(labels))
            own.append(dict(link=labels[sk],survey=tag,arm=axes,period=row[period],m=row.get(mass,''),known='',flag='',quality='oldD'))
    keep=lambda k:k
    q={x['id']:x['host']for x in project(Path('quiet/tables.csv'),'id host')}
    v={x['id']:x['host']for x in project(Path('north/tables.csv'),'id host')}
    t={x['id']:x['target_name']for x in project(Path('uves/ids.csv'),'id target_name')}
    use('nv','north/broad.csv','id','north/guard_priority.csv','hostname',v.__getitem__,dict(v00='N',v01='K',v02='S',v03='S').__getitem__,'p',None,'gaia_dr3_id')
    use('qr','quiet/broad.csv','id','quiet/hosts.csv','host',q.__getitem__,dict(q00='I',q01='N',q05='O').__getitem__,'p',None,'gaia')
    use('co','coralie/peaks.csv','label','coralie/stellar.csv','id',lambda j:j[:3],lambda j:'HL'if j.endswith('joint')else'H','P','mass','gaia')
    use('sp','spirou/peaks.csv.gz','star','spirou/astrometry.csv','name',keep,'S','P','msini','GCNS3')
    use('nr','nirps/peaks.csv.gz','star','nirps/scope.csv','target_name',keep,'RH')
    use('uv','uves/results/tops.csv.gz','id','uves/identities.csv','target_name',t.__getitem__,'HL','P','mass')
    use('hx','hires25/result/peaks.csv','id','hires25/priority.csv','id',keep,lambda j:'HL'if j=='h0517'else'EHL','P','mass')
    use('mx','xm/analysis/peaks.csv','host','xm/stars.csv','hostname',keep,{'GJ 3512':'C','GJ 9773':'C','Gliese 12':'NCM','LHS 3154':'P'}.__getitem__)
    use('yr','yields/results/peaks.csv','star','yields/stars.csv','hostname',keep,{'HD 147379':'C','Wolf 359':'SC','GJ 625':'NC'}.__getitem__,'P','M')
    use('nd','neid4/adapter/peaks.csv','star','neid4/stars.csv','hostname',keep,'CD','P','M')
    use('qa','joint725/results/peaks.csv','','joint725/stars.csv','target_name','Gl725A','OS','period')
    use('jv','joint1151/D_results/peaks.csv','','quiet/hosts.csv','host','GJ 1151','NCS','P','msini','gaia')
    use('jr','novelrv/results/peaks.csv','','novelrv/stars.csv','hostname','GJ 4274','S')
    use('dt','pairir/results/peaks.csv','track','pairir/stars.csv','hostname','Gl 445',lambda x:'C'if x=='DR1'else'CL')
    use('op','ohp/results/peaks.csv','track','ohp/stars.csv','hostname','GJ 411',lambda x:'OL'if x=='additional'else'OLCD','P','m')
    use('gp','gaps/results/peaks.csv','track','gaps/stars.csv','hostname','GJ 849',lambda x:'HC'if x=='precision'else'HCL','P','m')
    use('gg','harpn649/results/peaks.csv','track','harpn649/stars.csv','hostname','GJ 649',lambda x:'NC'if x=='precision'else'NCL','P','m')
    use('ro','ropes/results/peaks.csv','host','ropes/stars.csv','hostname',lambda x:'GJ 328'if x=='GJ'else'HD 176986',lambda x:'N'if x=='GJ'else'H','P','m')
    use('xr','xrayrv/results/peaks.csv','host','xrayrv/stars.csv','hostname',lambda x:'HD '+('164922'if x=='164'else'99492'),lambda x:'L'if x=='164'else'HL','P','m')
    ids=sorted(set(int(k[2])for k in labels))
    src=H.parent/'data/derived/gcns.parquet'
    cl=pq.read_table(src,columns='source_id ra dec parallax pmra pmdec name_2mass'.split(),filters=[('source_id','in',ids)],use_threads=False)
    allsrc={str(x['source_id']):x for x in cl.to_pylist()}
    if len(allsrc)!=len(ids):print('outside GCNS',[(k[:2],k[2])for k in labels if k[2]not in allsrc])
    m=association(s,c)
    for (tag,name,gid),code in labels.items():
        g=allsrc.get(gid)
        r=dict(link=code,survey=tag,name=name,nearest=gid,usable=int(bool(g)),ra=g['ra']if g else'',dec=g['dec']if g else'')
        extra.append(r)
    if save:
        for file,rows in [('our_stars.csv',extra),('our_peaks.csv',own)]:
            path=DP/file
            if path.exists():raise ValueError('existing')
            write(path,rows)
        jwrite(DP/'internal.json',dict(inputs=log,arms=mask,outputs={f:dig(DP/f)for f in ('our_stars.csv','our_peaks.csv')}))
    print('D summaries',len(extra),len(own))
    return m+extra,p+own
if __name__=='__main__':
    import sys
    m,p=go('--save'in sys.argv)
    z,c=pairs(m,p);print(len(c),sum(x['compared']for x in c),len(z))
    for r in z:
        if r['link1'][0]=='O'or r['link2'][0]=='O':
            print(*(r[k]for k in ('survey1','name1','survey2','name2')),round(num(r['period1']),3),round(num(r['period2']),3),r['known2'],r['flag2'],r['quality2'])
