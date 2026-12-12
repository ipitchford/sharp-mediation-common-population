"""Exercise transitions of the offline page in Node with a small DOM test double."""
from pathlib import Path
import subprocess,re,json
from fractions import Fraction as R
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from joint import enclose
from examples import study,tables
p=(root/'mediation-calculator.html').read_text()
ids=re.findall(r'\bid="([\w-]+)"',p)
assert len(ids)==len(set(ids))
a,b,q,*_=study(*tables()['MPP'])
values=[]
for i in range(81):
    e=R(i,1000)
    l,u,w=enclose(a[0],b[0],*q,R(8,5),R(8,5),e)
    values.append([f'{i/1000:.3f}',list(map(str,l+u))])
js="""
const {ids,samples}=JSON.parse(require('fs').readFileSync(0,'utf8'));
const elements=new Map(ids.map(v=>[v,{checked:false,value:'',classList:{toggle(){}},listeners:{},addEventListener(k,f){this.listeners[k]=f}}]));
const document={getElementById(id){if(!elements.has(id))throw Error('Missing element '+id);return elements.get(id)}};
const assert=require('assert/strict');
for(const [id,v] of Object.entries({mode:'directions',source:'MPP',k:'2',eventRow:'0',Fcap:'1.6',Gcap:'1.6'}))elements.get(id).value=v;
elements.get('linked').checked=true;
"""
js+='\n'.join(re.findall(r'<script[^>]*>(.*?)</script>',p,flags=re.S))
js+="""
function refresh(){by('form').listeners.submit({preventDefault(){}});assert.ok(!by('results').hidden,by('status').textContent)}
assert.ok(by('studylabel').textContent.includes('864'));
by('linked').checked=false;by('linked').listeners.change();
by('D').value='';refresh();assert.ok(by('range').textContent.endsWith('21.272%'));
by('mode').value='event';by('mode').listeners.change();
assert.ok(by('evtMessage').textContent.includes('excludes both'));
assert.ok(by('jointPanel').hidden);
const s=readStudy(by('rows').value,false);
for(const [e,exp] of samples){
 const res=jointBounds(s,0,cap('1.6'),cap('1.6'),movementFraction(e));
 assert.deepEqual(res.map(q=>q.str()),exp);
}
for(const [e,x,y] of [['0','Excluded','Excluded'],['.05','Excluded','Included'],['.07','Excluded','Included'],['.08','Included','Included']]){
 by('moveCap').value=e;by('moveCap').listeners.input();assert.ok(by('results').hidden);refresh();
 assert.equal(by('jointDirect').textContent,x);assert.equal(by('jointIndirect').textContent,y)
}
by('eventRow').value='1';by('eventRow').listeners.change();
assert.equal(by('jointDirect').textContent,'Unavailable');
assert.ok(by('guarantee').textContent.includes('Yes.'));
by('mode').value='directions';by('mode').listeners.change();
by('source').value='LRC';by('source').listeners.change();
assert.ok(by('studylabel').textContent.includes('3806'));
by('rev').checked=true;by('rev').listeners.change();
assert.ok(by('fraction').innerHTML.includes('1918'));
by('rows').value='0,0,0,0';by('rows').listeners.input();run();assert.ok(by('results').hidden);
console.log('Scripted control events, both case studies, validation, joint null decisions and 81 joint interval pairs passed.');
"""
subprocess.run(['node','-e',js],input=json.dumps({'ids':ids,'samples':values}),text=True,check=True)
