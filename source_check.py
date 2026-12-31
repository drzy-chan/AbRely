"""Optional read-only check against the seven *local* Edfors supplemental workbooks.

This program never fetches files. Supply a directory containing the files named in
validation_sources.json, or use edfors4.xlsx, ... , edfors12.xlsx as in the project cache.
"""
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import warnings

ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ValueError(message)


def label(value):
    token = re.sub('[^A-Z0-9]', '', str(value).strip().upper())
    return 'U251MG' if token == 'U251' else token


def audit(root):
    from openpyxl import load_workbook
    metadata = json.loads((ROOT/'validation_sources.json').read_text(encoding='utf-8'))
    files = {}
    for i, doc in metadata['supplements'].items():
        path = root / doc['url'].rsplit('/', 1)[-1]
        if not path.is_file():
            path = root / f'edfors{int(i)+3}.xlsx'
        require(path.is_file(), 'Missing supplementary data '+i)
        require(hashlib.sha256(path.read_bytes()).hexdigest() == doc['sha256'], 'Input hash mismatch '+i)
        files[int(i)] = path

    def rows(book, begin):
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='Unknown extension is not supported.*')
            wb = load_workbook(files[book], read_only=True, data_only=True)
            try:
                for idx, row in enumerate(wb.worksheets[0].iter_rows(min_row=begin, values_only=True), begin):
                    yield idx, row
            finally:
                wb.close()

    population = [(i, r) for i, r in rows(5, 4) if r[1] is not None]
    products = {r[1] for _, r in population}
    genes = {r[0] for _, r in population} - {'NA', None}
    lengths = {}
    for i, r in rows(1, 4):
        if r[0] in products and r[1] in genes:
            require((r[0], r[1]) not in lengths, 'Multiple matching length rows')
            # Only compare a scalar length. No sequence data are written to output.
            lengths[r[0], r[1]] = i, math.log(len(r[3].strip()))
    mass = {}
    for i, r in rows(8, 4):
        if r[0] in genes:
            require(r[0] not in mass, 'Ambiguous mass row')
            mass[r[0]] = i, math.log(float(r[3])), r[4]
    expr = {}
    table = rows(2, 3)
    header = [label(x) for x in next(table)[1][1:]]
    require(len(set(header)) == len(header) == 56, 'RNA reference headings')
    for i, r in table:
        if r[0] in genes:
            require(r[0] not in expr, 'Multiple expression rows')
            e = [math.log1p(float(t)) for t in r[1:]]
            expr[r[0]] = i, dict(zip(header, e)), sum(e) / len(e)
    require(set(expr) == set(mass) == genes, 'Missing reference')
    support = {}
    for j, start, panel in [(3, 5, 'TMT'), (4, 4, 'PRM')]:
        for i, r in rows(j, start):
            if r[1] is None:
                continue
            k = tuple(r[:3])
            require(k not in support, 'Repeated ancillary row')
            support[k] = panel, i, (r[3] not in ('NA', None) and float(r[3]) > 0)

    with (ROOT/'observations.csv').open(encoding='utf-8-sig', newline='') as fh:
        records = list(csv.DictReader(fh))
    lookup = {int(r['line']): r for r in records}
    done, excluded = set(), Counter()
    for i, (g, a, s, location, reading) in population:
        if any(x in (None, 'NA') for x in (g, a, s)):
            excluded['missing_key'] += 1
            continue
        if (g, a, s) not in support:
            excluded['no_match'] += 1
            continue
        panel, source_row, ok = support[g, a, s]
        if not ok:
            excluded['no_positive_support'] += 1
            continue
        require(i in lookup and i not in done, 'Cohort membership, row '+str(i))
        row = lookup[i]
        done.add(i)
        require(isinstance(reading, (int, float)) and reading >= 0, 'Unclear reading')
        require((reading > 0) == (location not in ('NA', None)), 'Location inconsistency')
        require(reading > 0 or location == 'NA', 'Missing and zero must not be conflated')
        t = label(s)
        eid, e, mean = expr[g]
        mid, weight, loc = mass[g]
        lid, length = lengths.get((a, g), ('', None))
        expected = dict(sample=t, target=g, product=a, panel=panel, y=int(reading > 0),
                        ms_row=source_row, rna_row=eid, length_row=lid, mass_row=mid, location=loc)
        for k, v in expected.items():
            require(str(v) == row[k], f'Line {i}, field {k}')
        for k, v in dict(log_length=length, log_mass=weight, log_tpm=e[t], rel_tpm=e[t]-mean).items():
            valid = row[k] == '' if v is None else math.isclose(float(row[k]), v, abs_tol=1.e-12, rel_tol=1.e-12)
            require(valid, f'Line {i}, derived field {k}')
    require(len(population) == 432 and len(done) == len(records) == 398, 'Expected 432 total and 398 matched')
    require(excluded == {'missing_key': 9, 'no_match': 23, 'no_positive_support': 2}, 'Study selection')
    # Trace the complete 42 x 11 grid. The metadata in sheet 9 are used only for
    # eligibility. They never become predictors or new WB outcomes.
    from collections import defaultdict
    history = {(r['product'],r['sample']):r for r in records if r['log_length']}
    catalog = {r['product']:r['target'] for r in history.values()}
    samples = {r['sample'] for r in history.values()}
    raw_wb = defaultdict(list)
    for i, r in population:
        raw_wb[(r[1],label(r[2]))].append((i,r[0]))
    table9 = rows(9,3)
    cols = next(table9)[1]
    by_target = defaultdict(list)
    for line, row in table9:
        if row[0] in catalog.values():
            by_target[row[0]].append((line,row))
    context = {}
    for sample in ('BJ','U251MG','CACO2'):
        js = [j for j, col in enumerate(cols) if label(str(col).split('_')[0]) == sample]
        require(len(js)==3, 'Companion columns')
        context[sample] = js
    peptides = cols.index('Unique peptides')
    with (ROOT/'support.csv').open(encoding='utf-8-sig',newline='') as stream:
        support_rows = list(csv.DictReader(stream))
    require(len(support_rows)==462 and {(v['product'],v['sample']) for v in support_rows} ==
            {(p,s) for p in catalog for s in samples}, 'Product/sample grid')
    for t in support_rows:
        product, sample = t['product'],t['sample']
        g = catalog[product]
        require(t['target_catalog']==g,'Product identity')
        key = (product,sample)
        wb = raw_wb.get(key,[])
        require(len(wb)<=1, 'Multiple source rows for this product/sample')
        expected = ('skip','no_background','','','')
        if key in history:
            r = history[key]
            require(wb==[(int(r['line']),g)],'Mismatched WB reference')
            expected = ('hold','observed',r['line'],'3' if r['panel']=='TMT' else '4',r['ms_row'])
        elif wb:
            require(wb[0][1] in (None,'NA'), 'Unexpected support exclusion')
            expected = ('skip','missing_target',str(wb[0][0]),'','')
        elif sample in context and len(by_target[g])==1:
            number, row = by_target[g][0]
            if (row[peptides] or 0)>=2 and all((row[j] or 0)>0 for j in context[sample]):
                expected = ('pending','unscored','','9',str(number))
        require(expected==tuple(t[k] for k in ('status','reason','wb_line','background_table','background_row')),
                'Eligibility mismatch for '+product+'/'+sample)
    require(Counter(t['reason'] for t in support_rows)==
            {'observed':313,'no_background':88,'unscored':60,'missing_target':1},'Eligibility counts')
    print('Verified all 462 eligibility decisions, including 60 background-only and 89 unsupported cells.')
    print('Verified seven SHA-256 hashes and all 398 outcomes, derived variables and source row links.')
    print('Source count:', len(population), 'Exclusions:', dict(excluded))
    print('Metadata from the project (RRIDs and fold IDs) not supplied by these workbooks.')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python source_check.py PATH_TO_SEVEN_WORKBOOKS')
    audit(Path(sys.argv[1]))
