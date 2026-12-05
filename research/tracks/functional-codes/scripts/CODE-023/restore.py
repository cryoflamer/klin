import pathlib,sys,json,hashlib,gzip,base64,mpmath as m
p=pathlib.Path(sys.argv[1]);manifest=json.loads((p/'manifest.json').read_text());f=manifest['files'][0]
b=(p/f['path']).read_bytes();assert len(b)==f['size'] and hashlib.sha256(b).hexdigest()==f['sha256']
raw=gzip.decompress(base64.b64decode(b));assert len(raw)==f['decoded_size'] and hashlib.sha256(raw).hexdigest()==f['decoded_sha256']
data=json.loads(raw);m.mp.dps=65
for n in [17,72]:
 rows=json.loads(data[f'c23-{n}.json']);assert [r['extra'] for r in rows]==[0,2,4,6]
 for r in rows:
  v={k:m.mp.make_mpf(tuple(r[k])) for k in ['A','raw','boundary','response','normalized']}
  assert abs(v['raw']+v['boundary']-v['response'])<m.mpf('1e-60')
  assert abs(v['response']/v['A']-v['normalized'])<m.mpf('1e-60')
  for s in r['seeds']:
   assert m.isfinite(m.mp.make_mpf(tuple(s['t']))) and m.isfinite(m.mp.make_mpf(tuple(s['dt'])))
 print(n,m.nstr(v['normalized'],20), 'restore PASS')
