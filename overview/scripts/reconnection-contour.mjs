// Research 196/202, middle positive root of the saddle-level cubic.
const zeta=8.8892564137184851,E=-1.1065989572735985;
const points=Array.from({length:361},(_,i)=>{
 const t=i*Math.PI/180,k=3-Math.sin(6*t),a=zeta/(3*k),s=Math.sqrt(a*a-2/k);
 const phi=Math.acos(Math.max(-1,Math.min(1,(2*a*a*a-6*a/k-E/k)/(2*s*s*s))))/3;
 const u=a+2*s*Math.cos(phi-2*Math.PI/3),r=Math.sqrt(u);
 return `(${(r*Math.cos(t)).toFixed(7)},${(r*Math.sin(t)).toFixed(7)})`;
});
console.log(points.join(' '));
