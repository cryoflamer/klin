# Load definitions without rerunning continuation.
exec(open('action.py').read().split('rows=[]')[0])
r=json.load(open('results.json'))['rows'][0];lam=m.mpf(r['lam']);root=m.mpf(r['xi'])
with open('section_inputs.txt','w') as f:
 for dx in map(m.mpf,['-.01','0','.01']):
  xi=root+dx;eta,D=geom(lam,xi)
  data=[]
  for k,index,stable in [(2,0,True),(4,4,False)]:
   o=orbit(lam,xi,k);x,y=o['points'][index];z=(x,y);J=m.eye(2)
   for i in (0,1,0,1,0,1):z,_,j=step(z,eta,D,i);J=j*J
   T=m.matrix([[m.mpf('.5'),0],[-1,2]]);J=T*J*T**-1
   tr=J[0,0]+J[1,1];ev=(tr+(-1 if stable else 1)*m.sqrt(tr*tr-4))/2
   v=m.matrix([J[0,1],ev-J[0,0]]);v/=m.norm(v)
   q,p=x/(2*lam),(2*y-x)/lam
   # Both branches approach q=0, inner q>0 and outer q<0.
   if v[0]*(1 if stable else -1)>0:v=-v
   data += [q,p,v[0],v[1],ev]
  f.write(' '.join(m.nstr(v,65) for v in [lam,xi,eta,D,*data])+'\n')
