import pathlib, sys, json, gzip, base64, hashlib, ast
p=pathlib.Path(sys.argv[1])
m=json.loads((p/'manifest.json').read_text())
data={}
for f in m['files']:
 b=(p/f['path']).read_bytes()
 assert len(b)==f['size'] and hashlib.sha256(b).hexdigest()==f['sha256']
 raw=gzip.decompress(base64.b64decode(b))
 assert len(raw)==f['decoded_size'] and hashlib.sha256(raw).hexdigest()==f['decoded_sha256']
 data[f['path']]=raw
rows=json.loads(data['state.json.gz.b64'])
c=ast.literal_eval(data['scan-positive.log.gz.b64'].decode().split('scan 1 ')[1])
assert len(rows)==6 and len(c)==84 and sum(x[2]==1 for x in c)==34
import mpmath as mp
mp.mp.dps=65
seeds=[mp.mp.make_mpf(tuple(r['seed'])) for r in rows if 'seed' in r]
assert len(seeds)==4 and all(t>0 for t in seeds)
print('restore PASS',len(c),len(seeds),[r['A'] for r in rows if 'A' in r])
