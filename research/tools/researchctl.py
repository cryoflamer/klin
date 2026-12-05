#!/usr/bin/env python3
"""Read-only Klin research navigation and integrity checks (standard library)."""
import argparse
import base64
import hashlib
import json
import re
import subprocess
import sys
import zlib
from pathlib import Path
from urllib.parse import unquote, urlsplit

SECTIONS = ('Goal', 'Proven', 'Formal', 'Numerical', 'Open', 'Checkpoint', 'Next', 'Dependencies')
FIELDS = ('Track', 'Workflow', 'Issue', 'Next ID', 'Source revision')
SHA = re.compile(r'[a-f0-9]{40}')
INDEX = 'research/infrastructure/legacy-index/index.json'
AUDIT = 'research/infrastructure/audit-13/inventory.json'


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def state(path):
    text = path.read_text(encoding='utf-8')
    fields = dict(re.findall(r'^([A-Za-z ]+): ([^\n]+)$', text, re.M))
    sections = dict(re.findall(r'^## ([^\n]+)\n(.*?)(?=^## |\Z)', text, re.M | re.S))
    return fields, sections, text


def tracks(root):
    return sorted((root / 'research/tracks').glob('*/STATE.md'))


def git(root, *args):
    return subprocess.run(['git', '-C', str(root), *args], capture_output=True, check=True).stdout


def safe(root, path):
    p = (root / path).resolve()
    if not p.is_relative_to(root.resolve()):
        raise ValueError('path outside repository: ' + str(path))
    return p


def entries(manifest):
    """Top-level historical and current schemas; nested metadata is not file storage."""
    f = manifest.get('files', manifest.get('file'))
    if isinstance(f, list):
        return [(v['name'], v, False) for v in f]
    if isinstance(f, str):
        return [(f, manifest, False)]
    if isinstance(f, dict) and 'name' in f:
        return [(f['name'], f, False)]
    if isinstance(f, dict):
        return [(k, v, True) for k, v in f.items()]
    raise ValueError('unsupported manifest file schema')


def validate(root, *, check_git=True):
    errors, warnings = [], []
    stats = dict(tracks=0, notes=0, legacy_paths=0, manifests=0, local_files=0, external_files=0)
    def err(msg): errors.append(str(msg))
    def warn(msg): warnings.append(str(msg))
    def exists(path, context):
        try:
            if not safe(root, path).exists(): err(f'{context}: missing {path}')
        except ValueError as e: err(e)
    def markdown(path, text):
        # Check simple Markdown links in infrastructure and track pages, not historical prose.
        for target in re.findall(r'\]\(([^)\n]+)\)', text):
            target = unquote(target.split('#', 1)[0])
            if not target: continue
            u = urlsplit(target)
            if u.scheme:
                m = re.fullmatch(r'/cryoflamer/klin/(?:blob|tree)/([a-f0-9]{40})/(.+)', u.path)
                if u.netloc == 'github.com' and m and check_git:
                    try: git(root, 'cat-file', '-e', m[1] + ':' + m[2])
                    except subprocess.CalledProcessError: err(f'{path}: unavailable pinned reference {target}')
                continue
            exists(path.parent.relative_to(root) / target, path.relative_to(root))
    seen_tracks = set()
    for path in tracks(root):
        stats['tracks'] += 1
        fields, sections, text = state(path)
        code = fields.get('Track', '')
        if not re.fullmatch(r'[A-Z]+', code) or code in seen_tracks: err(f'{path}: invalid or duplicate Track')
        seen_tracks.add(code)
        for k in FIELDS:
            if not fields.get(k): err(f'{path}: missing {k}')
        for k in SECTIONS:
            if not sections.get(k, '').strip(): err(f'{path}: missing section {k}')
        if fields.get('Workflow') not in ('active', 'deferred', 'blocked'): err(f'{path}: invalid Workflow')
        if not re.fullmatch(r'#\d+|none(?: .*)?', fields.get('Issue', '')): err(f'{path}: invalid Issue')
        revision = fields.get('Source revision', '')
        if not SHA.fullmatch(revision): err(f'{path}: invalid source revision')
        elif check_git:
            try: git(root, 'cat-file', '-e', revision + '^{commit}')
            except subprocess.CalledProcessError: err(f'{path}: source revision not present (use full Git history)')
        used = set()
        for note in sorted((path.parent / 'notes').glob('*.md')):
            if note.name == 'README.md': continue
            stats['notes'] += 1
            m = re.fullmatch(r'([A-Z]+)-(\d{3,})-[a-z0-9][a-z0-9-]*\.md', note.name)
            if not m or m[1] != code: err(f'{note}: invalid local ID'); continue
            n = int(m[2])
            if n < 1 or n in used or m[2] != f'{n:03d}': err(f'{note}: duplicate or noncanonical ID')
            used.add(n)
            heading = note.read_text(encoding='utf-8').splitlines()
            if not heading or not heading[0].startswith('# ') or not re.search(r'\b'+re.escape(code+'-'+m[2])+r'\b', heading[0]): err(f'{note}: missing ID in heading')
        expected = f'{code}-{max(used, default=0)+1:03d}'
        if fields.get('Next ID') != expected: err(f'{path}: expected Next ID {expected}')
        markdown(path, text)
        for page in path.parent.rglob('*.md'):
            if page != path: markdown(page, page.read_text(encoding='utf-8'))
    if not seen_tracks: err('no registered tracks')
    registry = root / 'research/tracks/README.md'
    if registry.is_file(): markdown(registry, registry.read_text(encoding='utf-8'))
    try:
        inv = load(root / AUDIT)
        idx = load(root / INDEX)
        records = inv['records']
        old_paths = {r['path'] for r in records}
        if len(old_paths) != len(records): err('duplicate audit paths')
        stats['legacy_paths'] = len(old_paths)
        for p in old_paths: exists(p, 'legacy audit')
        if check_git:
            snapshot = inv['snapshot']
            if not SHA.fullmatch(snapshot): raise ValueError('invalid audit snapshot')
            raw = git(root, 'ls-tree', '-r', '-z', snapshot, '--', 'research')
            historical = {}
            for entry in raw.split(b'\0'):
                if not entry: continue
                meta, name = entry.split(b'\t', 1)
                mode, kind, sha = meta.decode().split()
                if kind == 'blob': historical[name.decode('utf-8')] = sha
            if historical != {r['path']: r['blob'] for r in records}: err('audit snapshot tree mismatch')
        indexed = [r['path'] for r in idx['notes'] + idx['support']]
        expected = {r['path'] for r in records if r['kind'] != 'editorial'}
        if len(set(indexed)) != len(indexed) or set(indexed) != expected: err('legacy index coverage mismatch')
        for row in idx['support']:
            for p in row['notes']: exists(p, row['path'])
        for dep in idx['dependencies']:
            for p in [dep['source'], *dep['targets']]: exists(p, 'legacy dependency')
        for page in (root / INDEX).parent.glob('*.md'): markdown(page, page.read_text(encoding='utf-8'))
        # New old-style notes are visible, not silently treated as indexed.
        for p in (root / 'research').glob('[0-9]*.md'):
            if p.relative_to(root).as_posix() not in old_paths: warn(f'legacy delta not indexed: {p.name}')
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as e: err(f'legacy index: {e}')
    manifests = sorted((root / 'research/checkpoints').glob('**/manifest.json')) + sorted((root / 'research/tracks').glob('*/checkpoints/**/manifest.json'))
    for path in manifests:
        stats['manifests'] += 1
        label = path.relative_to(root)
        try:
            m = load(path)
            if not m.get('status'): err(f'{label}: missing status')
            if not m.get('next'): err(f'{label}: missing next')
            if not any(m.get(k) for k in ('source_revision','source_parent','code_blob')): err(f'{label}: missing source identity')
            rows = entries(m)
            if not rows: err(f'{label}: no files')
            if len({r[0] for r in rows}) != len(rows): err(f'{label}: duplicate file names')
            for name, f, rooted in rows:
                digest = f.get('sha256', '')
                if not re.fullmatch(r'[a-f0-9]{64}', digest) or not isinstance(f.get('bytes'), int) or f['bytes'] < 0:
                    err(f'{label}: invalid size or SHA-256 for {name}'); continue
                relative = Path(name) if rooted else path.parent.relative_to(root) / name
                p = safe(root, relative)
                external = any(f.get(k) for k in ('library_file_id','file_id','library_path','external_url'))
                if not p.is_file() and external:
                    stats['external_files'] += 1; warn(f'{label}: external bytes not checked: {name}'); continue
                if not p.is_file(): err(f'{label}: missing {relative}'); continue
                data = p.read_bytes()
                if len(data) != f['bytes'] or hashlib.sha256(data).hexdigest() != digest:
                    err(f'{label}: size/hash mismatch {relative}'); continue
                if f.get('git_blob') and hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest() != f['git_blob']:
                    err(f'{label}: Git blob mismatch {relative}'); continue
                if 'decoded_sha256' in f:
                    if p.suffix != '.b64': err(f'{label}: unknown encoded format {relative}'); continue
                    raw = base64.b64decode(b''.join(data.split()), validate=True)
                    if 'zlib' in str(m.get('format','')).lower(): raw = zlib.decompress(raw)
                    if len(raw) != f.get('decoded_bytes') or hashlib.sha256(raw).hexdigest() != f['decoded_sha256']:
                        err(f'{label}: decoded size/hash mismatch {relative}'); continue
                stats['local_files'] += 1
            if any(k in m for k in ('extension','extensions','guarded','last_guarded','endpoint','refinement')):
                warn(f'{label}: nested historical extension metadata not validated')
        except (OSError, ValueError, TypeError, KeyError, zlib.error) as e: err(f'{label}: {e}')
    return dict(ok=not errors, stats=stats, errors=errors, warnings=warnings)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[2])
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('status','next','index','dependencies'):
        p = sub.add_parser(cmd); p.add_argument('track', nargs='?')
    sub.add_parser('validate')
    args = parser.parse_args(argv); root = args.root.resolve()
    if args.cmd == 'validate':
        report = validate(root); print(json.dumps(report, ensure_ascii=False, indent=2)); return 0 if report['ok'] else 1
    code = args.track.upper() if args.track else None
    if args.cmd == 'index':
        idx = load(root / INDEX)
        for row in idx['notes']:
            if not code or row['track'] == code or code in row['secondary']: print(row['track'], row['path'])
        for p in tracks(root):
            f, _, _ = state(p)
            if not code or code == f['Track']:
                for n in sorted((p.parent/'notes').glob('*.md')):
                    if n.name != 'README.md': print(f['Track'], n.relative_to(root))
        return 0
    matches = [(p, *state(p)[:2]) for p in tracks(root) if not code or state(p)[0].get('Track') == code]
    if not matches: parser.error('unknown track')
    for path, f, sections in matches:
        print(f"{f['Track']} | {f['Workflow']} | {f['Issue']} | {f['Next ID']} | {path.relative_to(root)}")
        if args.cmd in ('next','dependencies'): print(sections[args.cmd.capitalize()].strip())
    return 0


if __name__ == '__main__':
    sys.exit(main())
