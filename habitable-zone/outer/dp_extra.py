"""Static TIC8 identity for the one resolved nearby source not covered by the earlier short-cadence index."""
from dp_ticmap import *
def find():
    star,=[x for x in read(DST/'gcns.csv') if x['source_id']=='4339465360510320128']
    assert star['name_2mass']=='16552527-0819207'
    m=DST/'star643.json';f=DST/'star643.csv'
    if m.exists()or f.exists()or shutil.disk_usage('.').free<10*1024**3:raise ValueError('closed')
    cols='ID GAIA ra dec Tmag pmRA pmDEC TWOMASS disposition duplicate_id'.split()
    data=dict(service='Mast.Catalogs.Filtered.Tic',params=dict(columns=','.join(cols),filters=[dict(paramName='TWOMASS',values=[star['name_2mass']])]),format='json',pagesize=8,page=1)
    d,b=get('https://mast.stsci.edu/api/v0/invoke',dict(request=json.dumps(data,separators=(',',':'))),45)
    if d.get('status')==200:
        t=json.loads(b,parse_float=str,parse_int=str);a=t.get('data',[])
        if a and len(a)<8 and all(r['TWOMASS']==star['name_2mass']and set(r)==set(cols)for r in a):
            write(f,a);d.update(output=dig(f),count=len(a));print(a)
        else:print('TIC shape',len(a),t.get('status'))
    print(d.get('status'),d.get('count'));jwrite(m,d)
if __name__=='__main__':find()
