from pathlib import Path
from zipfile import ZipFile
from xml.sax.saxutils import escape
import csv, re, hashlib, statistics, sys
from collections import Counter
import openpyxl

import argparse
parser=argparse.ArgumentParser(description="Append the two verified compatibility counts to the historical Table S6 workbook.")
for name in ("baseline_workbook", "group_audit_workbook", "baseline_keys", "digest_counts", "output_dir"):
    parser.add_argument(name,type=Path)
args=parser.parse_args()
base=args.baseline_workbook
checkbook=args.group_audit_workbook
run=args.output_dir
run.mkdir(parents=True,exist_ok=False)
dest=run/"Supplementary_Table_S6_R2_updated.xlsx"
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p, sheet=None):
    w = openpyxl.load_workbook(p, read_only=True)
    s = w[sheet] if sheet else w.active
    try:
        return w.sheetnames, list(s.values)
    finally:
        w.close()

before = {p:digest(p) for p in (base,checkbook)}
names, original = load(base)
_, audit = load(checkbook,'Full_master_group_audit')
key = lambda r: (str(r[0]),str(r[1]),*(str(x) for x in r[4:9]))
assert {key(r) for r in original[2:]} == {key(r) for r in audit[1:]}
with args.baseline_keys.open(encoding='utf-8',newline='') as f:
    rows = list(csv.DictReader(f,delimiter='\t'))
assert [tuple(x.values()) for x in rows] == [tuple(str(x) for x in (*r[:3],*r[4:9])) for r in original[2:]]
with args.digest_counts.open(encoding='utf-8',newline='') as f:
    counts = {x['group_id']: x for x in csv.DictReader(f,delimiter='\t')}
assert len(counts)==len(rows)==10094
assert all(x['status']=='PASS' for x in counts.values())
headers = ('Isoform digest-compatible peptide count','TrEMBL digest-compatible peptide count')
values = {i:(int(counts[str(r[0])]['R1_count']),int(counts[str(r[0])]['R2_count'])) for i,r in enumerate(original[2:],3)}
assert all(counts[str(r[0])]['master_accession']==r[1] for r in original[2:])
# Inject only O/P and their column metadata to retain the original OOXML payload and native print settings.
part = 'xl/worksheets/sheet1.xml'
row_pattern = re.compile(rb'(<row r="(\d+)"[^>]*>)(.*?)(</row>)')
def append(pair):
    start, number, body, end = pair.groups()
    row = int(number)
    if row < 2: return pair.group(0)
    if row == 2:
        cells = ''.join(f'<c r="{col}2" s="1" t="inlineStr"><is><t>{escape(label)}</t></is></c>' for col,label in zip('OP',headers))
    else:
        cells = ''.join(f'<c r="{col}{row}" s="2"><v>{val}</v></c>' for col,val in zip('OP',values[row]))
    return start.replace(b'spans="1:14"',b'spans="1:16"') + body + cells.encode() + end

staging = dest.with_suffix('.verified.tmp.xlsx')
with ZipFile(base) as src, ZipFile(staging,'x') as new:
    for member in src.infolist():
        data = src.read(member)
        if member.filename == part:
            data, n = row_pattern.subn(append,data)
            assert n==10096
            data = data.replace(b'A1:N10096',b'A1:P10096',1).replace(b'</cols>',b'<col min="15" max="16" width="48" customWidth="1"/></cols>',1)
        new.writestr(member,data)
new_names, actual = load(staging)
assert names==new_names and len(actual)==len(original)==10096
assert all(a[:14]==b and tuple(map(type,a[:14]))==tuple(map(type,b)) for a,b in zip(actual,original))
assert actual[1][14:]==headers and actual[0][14:]==(None,None)
assert all(actual[i-1][14:]==pair and all(type(v)==int for v in actual[i-1][14:]) for i,pair in values.items())
with ZipFile(base) as a, ZipFile(staging) as b:
    assert a.namelist()==b.namelist() and b.testzip() is None
    assert [name for name in a.namelist() if a.read(name)!=b.read(name)]==[part]
    x=b.read(part).replace(b'A1:P10096',b'A1:N10096',1).replace(b'<col min="15" max="16" width="48" customWidth="1"/>',b'',1).replace(b'spans="1:16"',b'spans="1:14"')
    assert re.sub(rb'<c r="[OP]\d+"[^>]*>.*?</c>',b'',x)==a.read(part)
assert all(digest(p)==h for p,h in before.items())
assert not dest.exists()
staging.rename(dest)
print('openpyxl',openpyxl.__version__,'python',sys.version)
