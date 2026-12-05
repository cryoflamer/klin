import base64
import hashlib
import json
import tempfile
import unittest
import zlib
from pathlib import Path
import researchctl as ctl


class IntegrityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        self.put('research/01-old.md', '# Old\n')
        self.put(ctl.AUDIT, {'records':[{'path':'research/01-old.md','kind':'note'}]})
        self.put(ctl.INDEX, {'notes':[{'path':'research/01-old.md','track':'MAG','secondary':[]}], 'support':[], 'dependencies':[]})
        self.track = 'research/tracks/mag/'
        self.state = 'Track: MAG\nWorkflow: active\nIssue: #10\nNext ID: MAG-002\nSource revision: '+ 'a'*40+'\n'+''.join('\n## '+x+'\ntext\n' for x in ctl.SECTIONS)
        self.put(self.track+'STATE.md', self.state)
        self.put(self.track+'notes/MAG-001-test.md', '# MAG-001 Test\n')
        self.cp = self.track+'checkpoints/MAG-001/'
        self.raw = b'actual numerical data\0'
        self.data = base64.b64encode(zlib.compress(self.raw))
        self.put(self.cp+'data.b64', self.data)
        self.meta = {'name':'data.b64', 'bytes':len(self.data), 'sha256':hashlib.sha256(self.data).hexdigest(), 'decoded_bytes':len(self.raw), 'decoded_sha256':hashlib.sha256(self.raw).hexdigest()}
        self.manifest = {'status':'accepted','next':'next','source_revision':'a'*40,'format':'base64 zlib','files':[self.meta]}
        self.put(self.cp+'manifest.json', self.manifest)

    def put(self, path, content):
        p = self.root / path; p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(content if isinstance(content, bytes) else (content if isinstance(content,str) else json.dumps(content)).encode())

    def report(self): return ctl.validate(self.root, check_git=False)

    def test_valid(self):
        r = self.report(); self.assertTrue(r['ok'], r); self.assertEqual(r['stats']['local_files'], 1)

    def test_missing_note(self):
        (self.root/'research/01-old.md').unlink(); self.assertFalse(self.report()['ok'])

    def test_bad_next_id(self):
        self.put(self.track+'STATE.md', self.state.replace('MAG-002','MAG-003')); self.assertFalse(self.report()['ok'])

    def test_duplicate_id(self):
        self.put(self.track+'notes/MAG-001-second.md','# MAG-001 second'); self.assertFalse(self.report()['ok'])

    def test_broken_link(self):
        self.put(self.track+'README.md','[missing](missing.md)'); self.assertFalse(self.report()['ok'])

    def test_bad_hash(self):
        self.put(self.cp+'data.b64', b'bad'); self.assertFalse(self.report()['ok'])

    def test_bad_decoded_hash(self):
        self.meta['decoded_sha256'] = '0'*64; self.put(self.cp+'manifest.json',self.manifest); self.assertFalse(self.report()['ok'])

    def test_external_warn(self):
        self.meta['library_file_id']='example'; (self.root/(self.cp+'data.b64')).unlink(); self.put(self.cp+'manifest.json',self.manifest)
        r=self.report(); self.assertTrue(r['ok']); self.assertEqual(r['stats']['external_files'],1); self.assertTrue(r['warnings'])

    def test_schemas(self):
        self.assertEqual(ctl.entries({'file':'x','sha256':'y'})[0][0],'x')
        self.assertEqual(ctl.entries({'file':{'name':'x'}})[0][0],'x')
        self.assertTrue(ctl.entries({'files':{'research/x':{}}})[0][2])

    def test_path_escape(self):
        self.meta['name']='../../../../../../../../etc/passwd'; self.put(self.cp+'manifest.json',self.manifest); self.assertFalse(self.report()['ok'])


if __name__ == '__main__': unittest.main()
