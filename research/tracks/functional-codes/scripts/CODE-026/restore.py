import base64,gzip,hashlib,json,sys
from pathlib import Path
import mpmath as m
p=Path(sys.argv[1]);manifest=json.loads((p/'manifest.json').read_text());entry=manifest['files'][0]
b=(p/entry['path']).read_bytes();assert len(b)==entry['size'] and hashlib.sha256(b).hexdigest()==entry['sha256']
raw=gzip.decompress(base64.b64decode(b));assert len(raw)==entry['decoded_size'] and hashlib.sha256(raw).hexdigest()==entry['decoded_sha256']
rows=json.loads(raw);assert [(r['n'],r['extra']) for r in rows]==[(17,0),(72,0),(17,2),(72,2)]
m.mp.dps=65;load=lambda x:m.mp.make_mpf(tuple(x));K=m.mpf('1.1813714997082354');beta=K/(2*(2*K-1))
for r in rows:
 e,d,a=[load(r[k]) for k in ('e','d','a')]
 assert abs(a*a*(beta-m.mpf('1.5')*e)-beta)<m.mpf('1e-60')
 assert load(r['min_fp'])>0 and load(r['mu'])>1 and load(r['closure'])<m.mpf('1e-45')
 for s in r['seeds']:
  assert load(s['t'])!=0 and load(s['det'])!=0 and load(s['defect'])<m.mpf('1e-42') and load(s['enddist'])<m.mpf('1e-5')
assert sum(len(r['seeds']) for r in rows)==8
print('PASS: four rows, eight seeds, checksums, beta and finite-orbit diagnostics')
