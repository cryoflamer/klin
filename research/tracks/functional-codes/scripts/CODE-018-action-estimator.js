// CODE-018; Node.js CLI, from repository root.
const fs=require("node:fs");
function audit(log15,log16,log17){
 const K=1.1813714997082354, f=q=>q+q*q/2, roots={17:.5119663357275047309871819383472199,305:.513732083501324336486827845565959}, centers={}, c={}, A={}, result=[];
 for(const n of [17,305]){
  let p=roots[n],q=Math.sqrt(1+2*p)-1;
  for(let i=0;i<(n-1)/2;i++){p=K*f(q)-p;q=2*(Math.sqrt(1+2*p)-1)-q}
  centers[n]=[q,p];
 }
 for(const l of log17.split("\n")){const m=l.match(/^n (\d+) phase \d+ fix residual \S+ D (\S+) mu (\S+)/);if(m)c[m[1]]=Number(m[2]);}
 let n=0;
 for(const l of log16.split("\n")){
  let m=l.match(/^orbit (\d+) mu /);if(m){n=Number(m[1]);continue}
  m=l.match(/^elementary 0 .*? area (\S+) twice /);if(m)A[n]=Number(m[1]);
 }
 function add(n,m,S,E,N,method){
  const raw=S/2, corrected=(S+E)/2, truth=A[n];
  result.push({n,m,N,method,S,E,raw,corrected,rawErrorPct:100*(raw/truth-1),correctedErrorPct:100*(corrected/truth-1)});
 }
 for(const l of log15.split("\n")){
  const m=l.match(/^AREA (\d+) (\d+) (129|257) (\S+).*? qends (\S+) (\S+)/);
  if(!m)continue;
  const [n,j,N,S,qa,qb]=m.slice(1).map(Number),[q,p]=centers[n];
  const d2=x=>(x-q)**2+(K*f(x)/2-p)**2;
  add(n,j,S,c[n]*(d2(qa)-d2(qb)),N,"held-out");
 }
 for(const l of log16.split("\n")){
  const m=l.match(/^M (\d+) (\d+) area (\S+).*?distance to middle phase \['([^']+)', '([^']+)'\]/);
  if(m){const [n,j,S,a,b]=m.slice(1).map(Number);add(n,j,S,c[n]*(a*a-b*b),null,"prior")}
 }
 if(result.length!==20)throw Error("row count");
 const ratios=[];
 for(let m=0;m<=6;m++){
  const a=result.find(x=>x.n===17&&x.m===m&&(x.N===257||x.N===null));
  const b=result.find(x=>x.n===305&&x.m===m&&(x.N===257||x.N===null));
  ratios.push({m,raw:Math.sqrt(a.raw/b.raw),corrected:Math.sqrt(a.corrected/b.corrected),reference:Math.sqrt(A[17]/A[305])});
 }
 return {centers,c,A,result,ratios};
}
const root="research/tracks/functional-codes/results/";
const out=audit(...["CODE-015-phase-family.log","CODE-016-action-limit.log","CODE-017-local-deficit.log"].map(p=>fs.readFileSync(root+p,"utf8")));
if(!out.result.every(x=>Number.isFinite(x.corrected)&&Math.abs(x.correctedErrorPct)<Math.abs(x.rawErrorPct)))throw Error("test failed");
console.log(JSON.stringify(out,null,2));
