"""Record static public-source checks for six Kepler directions before timing tests."""
from far_priority import narrow, REP, save
from pathlib import Path
import json
ALIASES=[
 [
  "8086878",
  "158495255",
  "2106033919358417664",
  "19102361+4359579"
 ],
 [
  "4735754",
  "121604520",
  "2099781855726568192",
  "19132759+3949455"
 ],
 [
  "10118339",
  "123130442",
  "2119405939256070144",
  "18425332+4708414"
 ],
 [
  "7501618",
  "123316903",
  "2104860293774948224",
  "18461711+4306204"
 ],
 [
  "7917325",
  "268826073",
  "2075979078261974656",
  "19573563+4341231"
 ],
 [
  "6104110",
  "120252747",
  "2103721779545244928",
  "18570891+4127454"
 ]
]
def main():
    data=[]
    for k,t,g,m in ALIASES:
        r=narrow(int(t),[k,t,g,m],'kic'+k+'_timing','kic'+k+'_pre')
        assert not any([r['n_notes'],r['tags'],r['text_hits'],r['uploads']])
        data.append(r)
    f=REP/'kepler_inner_guard'/'priority.json'
    if f.exists():assert json.loads(f.read_bytes())==data
    else:save(f,data)
if __name__=='__main__':main()

