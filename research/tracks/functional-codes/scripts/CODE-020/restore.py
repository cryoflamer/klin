import hashlib,json,sys,mpmath as m
x=json.load(open(sys.argv[1]));m.mp.dps=x['dps'];v=lambda a:m.mp.make_mpf(tuple(a))
K=v(x['K']);q,p=map(v,x['s']);arr=[]
for j in range(x['n']):
 arr.append([list(q._mpf_),list(p._mpf_)])
 P=K*(q+q*q/2)-p;q,p=2*(m.sqrt(1+2*P)-1)-q,P
h=hashlib.sha256(json.dumps(arr,separators=(',',':')).encode()).hexdigest()
assert h==x['orbit_sha256'];print('restore PASS',h)
