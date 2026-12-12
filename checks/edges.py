"""Exact regression checks for survival, movement and the prevalence guarantee."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from examples import *
from prevalence import safe,threshold
import json,subprocess
def paths():
    a,b,q,c,o,z=study(*tables()['MPP'])
    cols,_=split(a,b,exit_caps=[F(1,20),1])
    assert any(not y for col in cols for x,y in col)
    for col in cols:
        for up in (False,True):
            last=[F(1)]*len(col)
            for j,prob in enumerate(map(F,[1,1,1,'9/10','2/5','1/10',0])):
                val,r=optimise(col,prob,F(8,5),up)
                if j<2:
                    r=[u if y else max(u,(1-F(j,2))*max(r)) for (x,y),u in zip(col,r)]
                assert j or min(r)==1
                assert all(l>=v for l,v in zip(last,r))
                assert max(r)<=F(8,5)*min(r)
                assert sum(y*v for (x,y),v in zip(col,r))==prob*sum(y for x,y in col)
                if j>=2:assert sum(x*v for (x,y),v in zip(col,r))==val
                last=r
    for up in (False,True):
        for k in range(101):
            e=F(k,1000)
            # Binary principal strata 00, 01, 10, 11 supply a direct comparator.
            r=[a[0]-e,e,b[0]-a[0]+e,1-b[0]-e]
            check=0
            for j in (0,1):
                col=[(m*(i//2==j),m*(i%2==j)) for i,m in enumerate(r) if m and (i//2==j or i%2==j)]
                check+=optimise(col,q[j],F(8,5),up)[0]
            assert check==bounds(a,b,q,F(8,5),exit_caps=[e,1])[up]
    print('Survival regression and 202 binary transition comparisons passed.')
def test_js():
    values=[]
    def pair(z):return [str(z.numerator),str(z.denominator)]
    for f,g in [(2,2),(F(8,5),F(8,5)),(2,4),(4,2),(3,3),(5,5),(4,4),(F(247,100),F(247,100))]:
        l,h=threshold(f,g)
        for m in [F(i,100) for i in range(1,100)]+([l,h] if l else []):
            values.append([pair(m),pair(f),pair(g),safe(m,f,g)])
    assert safe(F(55,100),2,2) and not safe(F(56,100),2,2)
    html=(Path(__file__).resolve().parents[1]/'mediation-calculator.html').read_text()
    js=html.split('<script id="math">')[1].split('</script>')[0]+"""
const cases=JSON.parse(require('fs').readFileSync(0,'utf8'));
for(const item of cases){
 const inputs=item.slice(0,3).map(([n,d])=>new F(BigInt(n),BigInt(d)));
 if(guaranteed(...inputs)!==item[3])throw Error(JSON.stringify(item));
}
console.log('Prevalence decisions matched in',cases.length,'cases.');
"""
    subprocess.run(['node','-e',js],input=json.dumps(values),text=True,check=True)
if __name__=='__main__':paths();test_js()
