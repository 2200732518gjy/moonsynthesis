"""Protocol, CSV, SVG, malformed IO and sensitivity integration checks; stdlib only."""
import csv, io, json, pathlib, re, subprocess, tempfile, xml.etree.ElementTree as ET
ROOT = pathlib.Path(__file__).resolve().parents[1]
CLI = ROOT/'tools/synthesis.mjs'

def invoke(body, file=False):
    with tempfile.TemporaryDirectory() as d:
        if file:
            p = pathlib.Path(d)/'request.json'; p.write_bytes(body)
            return subprocess.run(['node',str(CLI),str(p)], capture_output=True, timeout=30)
        return subprocess.run(['node',str(CLI)],input=body,capture_output=True,timeout=30)

body = (ROOT/'examples/request.json').read_bytes()
# Only omission selects stdin. An explicit empty path must not read a valid pipe.
empty = subprocess.run(['node', str(CLI), ''], input=body, capture_output=True, timeout=10)
assert empty.returncode == 2 and empty.stdout == b'' and b'empty' in empty.stderr
process = invoke(body)
assert process.returncode == 0
response = json.loads(process.stdout)
assert response['ok']
r = response['results']
assert set(r) == {'summary','studies','leave-one-out','cumulative','subgroups','csv','svg'}
assert len(r['leave-one-out']) == 4 and len(r['cumulative']) == 3
assert r['cumulative'][-1]['analysis'] == r['summary']
assert len(r['subgroups']['groups']) == 2
rows = list(csv.reader(io.StringIO(r['csv'], newline='')))
assert len(rows) == 6 and all(len(row)==10 for row in rows)
assert rows[-1][0] == 'pooled'
ET.fromstring(r['svg'])
# Labels must round-trip in JSON, quote safely in CSV and remain passive SVG text.
request = json.loads(body)
request['studies'][0]['id'] = ' =SUM(1,2)"\n<script>&'
hostile = json.loads(invoke(json.dumps(request).encode()).stdout)['results']
assert hostile['studies'][0]['id'] == request['studies'][0]['id']
parsed = list(csv.reader(io.StringIO(hostile['csv'], newline='')))
assert parsed[1][1] == "'"+request['studies'][0]['id']
ET.fromstring(hostile['svg'])
assert '<script>' not in hostile['svg']
# A real apostrophe and an SVG fallback label must not collide with user IDs.
ids = ["=lab", "'=lab", "Study 4", "long label exceeding 24 characters"]
for study, label in zip(request['studies'], ids, strict=True):
    study['id'] = label
export = json.loads(invoke(json.dumps(request).encode()).stdout)['results']
assert [s['id'] for s in export['studies']] == ids
cells = list(csv.reader(io.StringIO(export['csv'], newline='')))
assert [row[1] for row in cells[1:-1]] == ["'=lab", "''=lab", *ids[2:]]
ns = '{http://www.w3.org/2000/svg}'
groups = ET.fromstring(export['svg']).findall(ns+'g')
assert [g.find(ns+'svg/'+ns+'text').text for g in groups] == [
    '1. =lab', "2. '=lab", '3. Study 4', '4. Study 4']
assert groups[-1].find(ns+'title').text == ids[-1]+' / '+request['studies'][-1]['group']
# Check geometry, not only the fallback string: glyphs vary between renderers.
wide = ['华东地区儿童营养干预多中心随机对照研究二十六期', 'W'*24, '短标题', '<&>'*8]
for study, label in zip(request['studies'], wide, strict=True):
    study['id'] = label
plot = json.loads(invoke(json.dumps(request).encode()).stdout)['results']
groups = ET.fromstring(plot['svg']).findall(ns+'g')
for i, (g, label) in enumerate(zip(groups, wide, strict=True), 1):
    box = g.find(ns+'svg')
    assert box.get('overflow') == 'hidden'
    assert float(box.get('x')) + float(box.get('width')) < 250 <= float(g.find(ns+'line').get('x1'))
    assert g.find(ns+'title').text == label+' / '+request['studies'][i-1]['group']
    shown = label if i == 3 else f'Study {i}'
    assert box.find(ns+'text').text == f'{i}. {shown}'
assert [s['id'] for s in plot['studies']] == wide
# XML end-of-line normalization must not alias distinct accepted identifiers.
labels = ['long-observation-reference-a'+sep+'b' for sep in ('\r','\n','\r\n','\t&#13; <&> 💎')]
for study, label in zip(request['studies'], labels, strict=True):
    study.update(id=label, group='G\r\nQ & &#13;')
request['outputs'] = ['svg', 'studies']
roundtrip = json.loads(invoke(json.dumps(request).encode()).stdout)['results']
titles = ET.fromstring(roundtrip['svg']).findall(ns+'g/'+ns+'title')
assert [t.text for t in titles] == [s['id']+' / '+s['group'] for s in request['studies']]
assert [s['id'] for s in roundtrip['studies']] == labels

# Decode the actual XML text, not the serialized markup or a re-encoded expectation.
def row_pair(text):
    left, right = text.split(' / ')
    return tuple(re.sub(r'\\([\\/])', r'\1', field) for field in (left, right))

pairs = [
    ('International clinical trial', 'A / B'), ('International clinical trial / A', 'B'),
    ('X /', 'Y'), ('X', '/ Y'), ('A/B', 'C/D'), ('短标题', ''),
    (r'A \/ B', ' / / <&>\r\n\\'), ('A / B', ' / / <&>\r\n\\'),
    ('💎 / / </title> &amp;', r'G \/ H'),
]
request['studies'] = [dict(id=label, group=group, effect=i, variance=1)
                      for i, (label, group) in enumerate(pairs)]
export = json.loads(invoke(json.dumps(request).encode()).stdout)['results']
titles = ET.fromstring(export['svg']).findall(ns+'g/'+ns+'title')
assert len({t.text for t in titles}) == len(pairs)
assert [row_pair(t.text) for t in titles] == pairs
assert [(s['id'], s['group']) for s in export['studies']] == pairs

for bad in [b'{}', b'[]', b'{"version":1,"version":1}', b'NaN', b'{"version":1e999}']:
    p = invoke(bad)
    assert p.returncode == 0 and json.loads(p.stdout)['ok'] is False
for bad in [b'\xff', b'x'*1048577]:
    assert invoke(bad).returncode == 2
assert json.loads(invoke(body, file=True).stdout)['ok']
assert invoke(b'x'*1048577, file=True).returncode == 2
# Preserve the exact decimal token through both dispatch paths.
for version in (1, 2):
    req = dict(version=version, studies=[
        dict(id=k, kind='log-rr', treatment=dict(events=99999999, total=100000000),
             control=dict(events=99999998, total=99999999)) for k in ('a','b')])
    if version == 2:
        req.update(names=[], moderators=[[], []], predict=[[]])
    doc = json.dumps(req)
    for token, valid in [(f'{version}00e-2', True), (f'{version}.00000000000000000001', False)]:
        sample = doc.replace(f'"version": {version}', f'"version": {token}')
        assert json.loads(invoke(sample.encode()).stdout)['ok'] is valid
    for token, valid in [('999999990e-1', True), ('99999999.000000001', False), ('1e-999', False)]:
        sample = doc.replace('"events": 99999999', f'"events": {token}')
        assert json.loads(invoke(sample.encode()).stdout)['ok'] is valid

# Deterministic short reads: check backing storage, not just bytes returned.
short_reads = r"""
import fs from 'node:fs';
import {pathToFileURL} from 'node:url';
const original = fs.readSync;
const buffers = new Set();
fs.readSync = (fd, buf, off, size, pos) => {
  if (fd !== 0) return original(fd, buf, off, size, pos);
  buffers.add(buf.buffer);
  return original(fd, buf, off, Math.min(5, size), pos);
};
await import(pathToFileURL(process.argv[1]));
if ([...buffers].reduce((n,b) => n + b.byteLength, 0) > 1048577) process.exitCode = 3;
"""
fragmented = subprocess.run(['node','--input-type=module','-e',short_reads,str(CLI)],
                            input=body, capture_output=True,timeout=30)
assert fragmented.returncode == 0 and json.loads(fragmented.stdout) == response
print(json.dumps(dict(workflow='seven outputs, sensitivity, hostile labels, malformed JSON, bounded UTF8 IO, v1/v2 exact integer tokens', passed=True)))
