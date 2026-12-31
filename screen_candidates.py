"""Metadata-only inventory. No study labels, experimental data or images are imported."""
import csv
from pathlib import Path
from collections import defaultdict
import sys
import hashlib
import json

ROOT = Path(__file__).resolve().parent
DATA = ROOT


def get(name):
    with (DATA / name).open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def validate(workbook):
    from openpyxl import load_workbook
    src = json.loads((DATA/'validation_sources.json').read_text(encoding='utf-8'))['inventory']
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != src['sha256']:
        raise ValueError('Unexpected source spreadsheet')
    b = load_workbook(workbook, read_only=True, data_only=True)
    original = []
    for i, r in enumerate(b.worksheets[0].values, 1):
        if type(r[0]) != int:
            continue
        link = r[11] if r[11] != '-' else r[12]
        original.append([str(i), r[2], r[3], str(r[6]), link])
    b.close()
    if original != [list(r.values()) for r in get('fig1_metadata.csv')]:
        raise ValueError('Metadata do not match the published workbook')
    print('Source roster matches Figure 1, source data 1.')


def run(destination):
    destination.mkdir(exist_ok=True,parents=True)
    seen = {r['symbol']: set(r['appears_in'].split('|')) for r in get('project_symbols.csv')}
    groups = defaultdict(list)
    results = []
    for r in get('fig1_metadata.csv'):
        match = seen.get(r['symbol'].strip().upper(), set())
        status = ('source55' if 'sources55' in match else
                  'endpoint' if match - {'wide','talk_case'} else
                  'shown_example' if 'talk_case' in match else
                  'wide_only' if 'wide' in match else 'needs_review')
        groups[status].append(int(r['reported_count']))
        results.append(dict(**r,screen=status, seen_in='|'.join(sorted(match))))
    if len(results)!=65 or sum(sum(x) for x in groups.values())!=614:
        raise ValueError('Mismatch against published counts')
    for k,v in sorted(groups.items()):
        print(k, len(v), sum(v))
    with (destination/'candidate_inventory.csv').open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(results[0]))
        out.writeheader()
        out.writerows(results)


if __name__=='__main__':
    if len(sys.argv)>2:
        validate(Path(sys.argv[2]))
    run(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'rerun')
