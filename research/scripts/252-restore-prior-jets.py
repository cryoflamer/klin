"""Reconstruct previous accepted finite representatives, without later free choices."""
import json,sys
from pathlib import Path
N=int(sys.argv[1]);assert N in (9,11,13)
source=Path(__file__).with_name('249-magnetic-degree15.py').read_text().split('c=QQ(223,80);')[0].replace('N=15',f'N={N}')
exec(source)
params=[QQ(223,80),QQ(1439989,237440),QQ(4177661533,370406400),QQ(226767022699487,11868932275200)]
choices={7:[QQ(6091,11872)],9:[QQ(9540095,7408128)],11:[QQ(1650303424368931,103583408947200),QQ(29968804648129,17263901491200)]}
choices={k:v for k,v in choices.items() if k<=N-4}
params=params[:(N-7)//2]+[QQ.zero]*(4-(N-7)//2)
n,obs,rec=solve(*params,choices=choices,verbose=False);assert n==N+1 and not obs
out={'degree':N,'boundary':[str(QQ(7,8))]+[str(c) for c in params[:(N-7)//2]],'records':[[n,list(map(str,p)),list(map(str,q)),k] for n,p,q,k in rec]}
Path(f'jet{N}.json').write_text(json.dumps(out)+'\n');print('restored',N,flush=True)
