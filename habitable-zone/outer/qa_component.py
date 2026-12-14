"""One extra community search for the secondary name supplied by raw public ExoFOP."""
from qa_static import *
def secondary():
    if (QA/'time_lock.json').exists():raise ValueError('sealed')
    q=rows()[1];tic=q['tic']
    ids=json.loads((QA/'public'/tic/'metadata.json').read_bytes())['names']
    tm=re.search('2MASS J([0-9]+[+-][0-9]+)',ids).group(1)
    q['tm']=tm
    alt=report([q],{tic:[*names()[q['target_name']],tm,'LHS 59','WDS J18428+5938 B']})
    jwrite(QA/'secondary.json',alt);print(tm,len(alt['hits'][tic]))
if __name__=='__main__':secondary()
