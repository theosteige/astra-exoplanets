"""Additional searches for single and multiple epochs of this target."""
from epic211_pull import *
import xml.etree.ElementTree as ET
LAM='https://www.lamost.org/dr12/v2.0/'
def cone():
    url='https://vizier.cfa.harvard.edu/viz-bin/votable'
    x=get('vizier/catalogues.vot',url,{'-c':f'{RA} {DEC}','-c.rs':'5','-out.max':'100'},timeout=235)
    if not x:return
    found={}
    for t in ET.fromstring(x).findall('.//{*}TABLE'):
        fields=[f.get('name')for f in t.findall('{*}FIELD')]
        rows=[dict(zip(fields,[d.text or ''for d in r]))for r in t.findall('.//{*}TR')]
        if rows:found[t.get('name')]=dict(description=t.findtext('{*}DESCRIPTION'),rows=rows)
    print('VizieR',len(found),list(found))
    for k,x in found.items():
        if any('rv'in j.lower() or 'vel'in j.lower()for j in x['rows'][0]):print('RV?',k,str(x['rows'][0])[:500])
    put(R/'vizier_matches.json',emit(found))
def lam():
    base=LAM+'voservice/'
    for key,url,params in [('cone.vot',base+'conesearch',dict(RA=RA,DEC=DEC,SR=.0025)),('tap.xml',base+'tap/tables',None),('tap.html',base+'tap',None),('vos.html',base,None)]:
        get('lamost/'+key,url,params,timeout=40)
def apogee():
    base='https://vizier.cfa.harvard.edu/viz-bin/votable'
    get('vizier/rv.vot',base,{'-source':'III/284,III/286,III/290,III/291,III/293,III/294,III/296,III/298,III/299,III/300,III/301,III/302,III/303,III/304,III/305,III/306,III/307,III/308,III/309,III/310,III/311,III/312,III/313,III/314,III/315,III/316,III/317,III/318,III/319,III/320','-c':f'{RA} {DEC}','-c.rs':'8','-out.all':'','-out.max':'1000'},timeout=190)
    sql=f'SELECT TOP 500 p.specObjID,p.ra,p.dec,p.survey,p.instrument,p.plate,p.mjd,p.fiberID,p.class,p.subclass,p.z,p.zErr,p.zWarning,p.snMedian FROM dbo.fGetNearbySpecObjEq({RA},{DEC},0.17) AS n JOIN SpecObjAll AS p ON p.specObjID=n.specObjID'
    get('sdss/near.csv','https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',dict(cmd=sql,format='csv'))
    sql=f'SELECT TOP 500 * FROM apogeeStar WHERE ra BETWEEN {RA-.003} AND {RA+.003} AND dec BETWEEN {DEC-.003} AND {DEC+.003}'
    get('sdss/apogee.csv','https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch',dict(cmd=sql,format='csv'))
if __name__=='__main__':
    with ThreadPoolExecutor(3)as p:list(p.map(lambda f:f(),[lam,cone,apogee]))
def mrs():
    for table in ['med_combined','med_catalogue','catalogue']:
        lim=f'ra BETWEEN {RA-.004} AND {RA+.004} AND dec BETWEEN {DEC-.004} AND {DEC+.004}'
        sql=f'SELECT TOP 500 * FROM "public".{table} WHERE {lim}'
        a=get(f'lamost/{table}.vot',LAM+'voservice/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='votable',QUERY=sql),timeout=90)
        if a:
            root=ET.fromstring(a)
            print(table,len(root.findall('.//{*}TR')),[t.attrib for t in root.findall('.//{*}INFO')])
def lrs():
    c=ET.parse(SRC/'lamost/cone.vot')
    for tr in c.findall('.//{*}TR'):
        obsid=tr[0].text
        assert obsid.isdigit()
        get('lamost/'+obsid+'.fits',LAM+'spectrum/fits/'+obsid,timeout=80)
def retry_rvs(fmt='votable',post=False,valid='false'):
    args=dict(VALID_DATA=valid,ID=GID,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT=fmt,RETRIEVAL_TYPE='EPOCH_SPECTRUM_RVS',USE_ZIP_ALWAYS='true')
    return get('esa/rvs_'+str(post)+'_'+fmt+'_'+valid+'.zip','https://gea.esac.esa.int/data-server/data',args,post=post,timeout=240)
