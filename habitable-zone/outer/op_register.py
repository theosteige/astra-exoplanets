"""Find publicly documented services and catalog descriptions of OHP products."""
from op_portal import *
def reg(name,query):
    f=A/(name+'.csv.gz');m=A/(name+'.json')
    if m.exists():return
    h,b=get('https://dc.g-vo.org/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),65)
    if h.get('status')==200:
        x=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))));h['count']=len(x)
        if x:write(f,x);h['output']=dig(f)
        print(name,len(x),flush=True)
    else:
        h['cause']=' '.join(re.sub(r'<[^>]*>',' ',b.decode(errors='replace')).split())[:240]
        print(name,h['cause'][:130],flush=True)
    jwrite(m,h);time.sleep(1.8)
if __name__=='__main__':
    q="SELECT TOP 2500 ivoid,res_title,standard_id,access_url FROM rr.resource NATURAL JOIN rr.capability NATURAL JOIN rr.interface WHERE (1=ivo_nocasematch(res_title,'%SOPHIE%') OR 1=ivo_nocasematch(res_title,'%Haute Provence%') OR 1=ivo_nocasematch(access_url,'%obs-hp.fr%')) AND ivoid NOT LIKE 'ivo://cds.vizier/%'"
    reg('vo_ohp',q)
    q="SELECT TOP 6500 ivoid,res_title,table_name,table_description,nrows FROM rr.res_table NATURAL JOIN rr.resource WHERE (1=ivo_nocasematch(res_title,'%SOPHIE%') OR 1=ivo_nocasematch(table_description,'%SOPHIE%'))"
    reg('vo_survey',q)
