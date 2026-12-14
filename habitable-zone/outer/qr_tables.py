"""Specify exact primary tables and metadata fields, no measurement downloads."""
from qr_prior import *
TABLES=[
('GJ 3988','J/A+A/680/A28/gj3988rv','multiple',0),
('GJ 1151','J/A+A/671/A50/tablec1','HARPS-N',0),
('GJ 1151','J/A+A/671/A50/tablec2','CARMENES',0),
('KOBE-1','J/A+A/694/A15/tablef2','CARMENES',2400000),
('TOI-5789','J/A+A/707/A197/tablea1','HARPS-N',2450000),
('Gl 725 A','J/A+A/693/A164/tablea1','SOPHIE',2400000),
('G 264-012','J/A+A/650/A188/tableb1','multiple',0),
('GJ 536','J/A+A/702/A121/spec','multiple',2450000),
('HD 176986','J/A+A/705/A252/yararava','multiple',2400000),
('HD 176986','J/A+A/705/A252/yararav1','multiple',2400000),
('GJ 3998','J/A+A/695/A62/harpsn','HARPS-N',2400000),
('Wolf 1069','J/A+A/670/A84/carm-rv','CARMENES',0)]
def run():
    if (Q/'time_lock.json').is_file():raise FileExistsError
    schema={x['path']:x['fields']for x in map(json.loads,(Q/'schema.jsonl').read_text().splitlines())}
    cat={(x['host'],x['path']):x for x in read(Q/'viz.csv')}
    stars={r['host']:r for r in read(Q/'hosts.csv')}
    rows=[]
    for i,(k,p,inst,off)in enumerate(TABLES):
        assert k in TARGETS and k not in BANNED and not stars[k]['k2']
        t=cat[k,p];meta=schema[p]
        stamp,=[x['field']for x in meta if 'time.epoch'in x['meaning']]
        assert stamp in ('BJD','Time')
        fields=['recno',stamp]
        if 'Inst'in [x['field']for x in meta]:fields.append('Inst')
        row=dict(id='q%02d'%i,host=k,tic=stars[k]['tic'],code=t['code'],path=p,expected=t['n'],fields=','.join(fields),stamp=stamp,offset=off,facility=inst)
        rows.append(row)
    write(Q/'tables.csv',rows);print(len(rows),sum(int(x['expected'])for x in rows),'metadata rows')
if __name__=='__main__':run()
