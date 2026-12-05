import json,gzip,base64,hashlib,sys
from pathlib import Path
import mpmath as m
m.mp.dps=65
p=Path(sys.argv[1]);manifest=json.loads((p/'manifest.json').read_text());entry=manifest['files'][0]
b=(p/entry['path']).read_bytes();assert len(b)==entry['size'] and hashlib.sha256(b).hexdigest()==entry['sha256']
raw=gzip.decompress(base64.b64decode(b));assert len(raw)==entry['decoded_size'] and hashlib.sha256(raw).hexdigest()==entry['decoded_sha256']
rows=json.loads(raw);assert [(r['n'],r['extra']) for r in rows]==[(17,0),(72,0),(17,2),(72,2)]
mpf=lambda x:m.mp.make_mpf(tuple(x))
for r in rows:
 for key in ('e','a','rt','mu','A','closure','qmin','qmax','min_fp'):mpf(r[key])
 for key in ('s','v'):list(map(mpf,r[key]))
 assert len(r['seeds'])==2 and mpf(r['min_fp'])>0 and mpf(r['mu'])>1
 for z in r['seeds']:
  for key in ('t','det','enddist','defect'):mpf(z[key])
  list(map(mpf,z['center']))
  assert abs(mpf(z['det']))>0 and mpf(z['defect'])<m.mpf('1e-42')
assert all(r['a']==rows[0]['a'] and r['e']==rows[0]['e'] for r in rows)
print('restore PASS',len(rows),sum(len(r['seeds']) for r in rows),'a',m.nstr(mpf(rows[0]['a']),22),'e',m.nstr(mpf(rows[0]['e']),22))
