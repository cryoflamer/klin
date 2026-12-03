import math
from pathlib import Path
import sys
m=0;d={}
for l in Path(sys.argv[1]).read_text().splitlines():
 a=l.split()
 if a[0]=='class':m=int(a[1]);h=float(a[3]);d[m]=[h,{}]
 if a[0]=='q':d[m][1][int(a[1])]=list(map(float,a[2:]))
for m,(h,x) in d.items():
 W0=x[140][0];gap=x[140][1];I=x[m][0]-W0; a=I*math.exp(h*m); ratio=(x[m+1][0]-W0)/I; he=-math.log(ratio); eff=2*math.pi**2*gap/(h*h*I); effM=eff*math.exp(h*((m+math.sqrt(m*m+4))/2-m)); R=max(x[m][3:]); print(m,'A',a,'h_eff',he,'K_eff',eff,'K_eff_M',effM,'R',R,'R_eff',eff/4,'ratio',eff/(4*R))
