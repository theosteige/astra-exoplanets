from kp_form import *
def run():
    p=P/'listing_lock.json';old=P/'time_lock.json'
    if p.exists():raise FileExistsError
    h=authorized(META)[0];assert h['label']=='52711'
    ids=[x['koaid']for x in listings(h,read(P/'dates/k00.csv.gz'))]
    files={Path(k)for k in json.loads(old.read_bytes())['files']}
    files.update((old,Path('kp_form.py'),Path('kp_list_lock.py'),Path('kp_retry.py'),P/'publicform.json',P/'dds_status.json',P/'dds_notebook.json'))
    files.update((P/'dates').glob('*'))
    jwrite(p,dict(utc=now(),role='Exact KOAID public metadata search on previously registered HD 52711 only. Do not request science products, measurements, file packaging, previews or nonpublic access. Stop if unavailable.',koaid=ids,files={str(f):dig(f)for f in sorted(files)}))
    code=dig(p);print(code,len(files),sum(f.stat().st_size for f in files),authorize(code))
if __name__=='__main__':run()
