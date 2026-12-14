"""Read only the two 2016 C8 uploads after the fixed C8 test decision."""
import hashlib,json,re
from pathlib import Path
import pymupdf as pdf
from public_records import R,fetch
home=Path(__file__).resolve().parents[1]/'reports'
c=home/'epic220166618/c8'
def run():
    assert hashlib.sha256((c/'lock.json').read_bytes()).hexdigest()=='fb8fc65ea20494ab3211c3cef15376d3139c835b2fb64a5fe8cac17eb269c620'
    assert (c/'OUTCOME.md').is_file() and (c/'result.json').is_file()
    root=R/'248342667'
    x=json.loads((root/'exofop.json').read_bytes())
    tags={'439380':'220166618P-ep20160806.csv','367040':'220166618P-ep20160806.pdf'}
    out=[]
    for i in x['files']:
        fid=str(i['fid'])
        assert tags[fid]==i['fname'] and i['ftype']=='Photometry'
        path=root/'c8uploads'/tags[fid]
        blob=fetch(path,'https://exofop.ipac.caltech.edu/tess/get_file.php?id='+fid)
        if not blob:
            out.append(dict(file=path.name,status='missing'))
            continue
        rec=dict(file=path.name,meta=json.loads(path.with_suffix(path.suffix+'.meta').read_bytes()))
        if path.suffix=='.pdf':
            with pdf.open(path) as doc:
                s='\n'.join(page.get_text() for page in doc)
                rec['pages']=len(doc)
        else:
            s=blob.decode('utf-8')
            rec['rows']=len(s.splitlines())
        rec['header']=s[:245]
        rec['terms']=[l[:160] for l in s.splitlines() if re.search('period|ephemer|planet|TCE|candidate|transit|eclips|ctoi|binary',l,re.I)][:15]
        out.append(rec)
        print(path.name,rec.get('rows'),rec.get('pages'),s[:125],rec['terms'][:2])
    (c/'uploads.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()

