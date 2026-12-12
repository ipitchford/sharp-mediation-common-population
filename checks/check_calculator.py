"""Optional browser-calculator parity test. Requires Python 3 and Node.js with BigInt.
Run from the bundle root with python checks/check_calculator.py.
No external modules or network connections are used.
"""
from pathlib import Path
import json
import random
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from examples import tables, thresh
from mediation import study, bounds, F
from proxy import enclose

rng = random.Random(1490)

def source(C, T):
    return '\n'.join(','.join(map(str, c + t)) for c, t in zip(C, T))

def count():
    n = rng.randrange(1, 2001)
    return rng.choice([rng.randrange(n + 1) for _ in range(3)] + [0, n]), n

def cases():
    for name, arms in tables().items():
        if name not in ('MPP', 'LRC'):
            continue
        for rev in (False, True):
            C, T = [[(n-x if rev else x, n) for x, n in arm] for arm in arms]
            a, b, q, p0, obs, p1 = study(C, T)
            for mode in ('both', 'sharp', 'SW'):
                for label, p in [('p0', p0), ('p1', p1)]:
                    hi = thresh(a, b, q, p, obs, mode, n=48)[1]
                    yield dict(data=source(*arms), mode=mode, rev=rev, target=label, val=float(hi))
    for name, arms in tables().items():
        if name not in ('MPP', 'LRC'):
            continue
        a,b,q,*_=study(*arms)
        for index in (0,1):
            for f,g in [('1.6','1.6'),('2','1.4'),('1','2')]:
                for up in (False,True):
                    l,h,n=enclose(a[index],b[index],[q[1-index],q[index]],F(f),F(g),up,F(1,10000))
                    yield dict(data=source(*arms),event=True,f=f,g=g,up=up,index=index,l=str(l),h=str(h),n=n)
    for _ in range(1000):
        k = rng.choice([2, 2, 2, 3, 4, 5, 10])
        C, T = [[count() for _ in range(k)] for _ in range(2)]
        a, b, q, p0, obs, p1 = study(C, T)
        d, h, g = [rng.choice([None, '1', '1.01', '1.05', '1.8', '2', '4.75', '10', '1000'])
                   for _ in range(3)]
        g = g or '2.9'
        l, u = bounds(a, b, q, g, d, h)
        yield dict(data=source(C, T), d=d, h=h, g=g, l=str(l), u=str(u),
                   p0=str(p0), p1=str(p1), obs=str(obs))

js = (ROOT / 'mediation-calculator.html').read_text(encoding='utf8').split(
    '<script id="math">')[1].split('</script>')[0] + """
const cases=JSON.parse(require('fs').readFileSync(0,'utf8'));
let error=0, tests=0, events=0;
for(const t of cases){
  const s=readStudy(t.data,t.rev);
  if(t.event){
    const [l,h,n,wide]=eventBounds(s,t.index,cap(t.f),cap(t.g),t.up);
    if(l.str()!==t.l||h.str()!==t.h||n!==t.n||wide)throw Error(JSON.stringify(t));
    const [ll,hh]=eventBounds(s,t.index,cap(t.f),cap(t.g),t.up,1);
    if(ll.cmp(l)>0||hh.cmp(h)<0)throw Error("Coarse enclosure failed");
    ++events;
  }else if(t.mode){
    const y=threshold(s,s[t.target],t.mode);
    if(!y)throw Error(JSON.stringify(t));
    const diff=Math.abs(Number(y.n)/Number(y.d)-t.val);
    if(!(diff<1e-8))throw Error(JSON.stringify(t));
    error=Math.max(diff,error);
    ++tests;
  }else{
    const [l,u]=bounds(s,t.d?cap(t.d):null,t.h?cap(t.h):null,cap(t.g));
    if(l.str()!==t.l||u.str()!==t.u||s.p0.str()!==t.p0||s.p1.str()!==t.p1||s.obs.str()!==t.obs)
        throw Error(JSON.stringify(t));
  }
}
if(tests!==24)throw Error('Wrong number of threshold comparisons');
if(events!==24)throw Error('Wrong number of event tests');
console.log('Exact agreement for',events,'event endpoint enclosures and successful early-stop checks.');
console.log('Exact agreement on',cases.length-tests-events,'data and endpoint pairs.');
console.log(tests,'threshold comparisons. Maximum absolute difference',error);
"""
if __name__ == '__main__':
    subprocess.run(['node', '-e', js], input=json.dumps(list(cases())), text=True, check=True)
