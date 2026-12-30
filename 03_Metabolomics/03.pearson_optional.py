#!/usr/bin/env python3
"""NEW optional reconstruction, not the original provider's code.

Run from the unpacked A23 folder (replace AB with CD for the other comparison).
    python 03_code/pearson_optional.py AB --template
    python 03_code/pearson_optional.py AB --template --all
    python 03_code/pearson_optional.py AB --virus matched_AB.tsv

The blank templates in 07_optional/ contain the exact sample IDs from the
metabolite workbooks. Fill a copy using independently matched, sample-level
virus abundances. No such values are supplied here. A23 in D_vs_C is a sample
ID. It is unrelated to the feature name A23_k149_1012. Never infer groups from
ID prefixes. Use the provider's actual abundance scale for a valid comparison.

Input TSV or CSV: one row per sample, first column sample_id, followed by a
single A23_k149_1012 column or the provider's ten viral_feature_ID columns.
The original provider column name may also be used for A23_k149_1012.

Two-sided, unadjusted Pearson tests use the 12 paired values as supplied,
pooled within each comparison, without transformation, group adjustment,
imputation or FDR correction. Only the original set of pairs is assessed.
The output is an independent check. The provider's upstream preprocessing
may differ. Never substitute A23-only tests for the ten-feature FDR family.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
import openpyxl
from scipy.stats import pearsonr


ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / '01_inputs'
OUT = ROOT / '07_optional'
ALIAS = 'A23_k149_1012'
A23 = 's_Sigmofec_virus_UA08Rod_6083'
SHEETS = {'AB': 'B_vs_A', 'CD': 'D_vs_C'}


def read_edges(comp):
    """Use the supplied feature set and keep POS and NEG separate."""
    path = SRC / f'{comp}.metavirus.vs.metabolism_pearson_none_p1_r0.edge.xls'
    edges, viruses, metabolites = {}, [], set()
    with path.open(encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            v = row['viral_feature_ID']
            m = (row['ion_mode'], row['metabolite_feature_ID'])
            if (v, m) in edges:
                raise ValueError(f'Duplicate pair: {v}, {m}')
            edges[v, m] = (float(row['signed_Pearson_r']), float(row['pvalue']))
            if v not in viruses:
                viruses.append(v)
            metabolites.add(m)
    if (A23 not in viruses or len(viruses) != 10 or
            len(edges) != 10 * len(metabolites) or
            len(edges) != {'AB': 11070, 'CD': 9210}[comp]):
        raise ValueError('Expected the complete ten-feature company edge table.')
    return edges, viruses, metabolites


def read_metabolites(comp, wanted, headers_only=False):
    """Read the sample columns delimited by SubClass and Average(...)."""
    samples, matrix = [], {}
    for mode in ('NEG', 'POS'):
        wb = openpyxl.load_workbook(SRC / f'finished_result_{mode.lower()}.xlsx',
                                    data_only=True, read_only=True)
        try:
            sheet = wb[SHEETS[comp]]
            # Both source workbooks incorrectly declare an A1-only dimension.
            sheet.reset_dimensions()
            rows = sheet.iter_rows(values_only=True)
            head = next(rows)
            start = head.index('SubClass') + 1
            stop = next(i for i, h in enumerate(head) if str(h).startswith('Average('))
            ids = list(head[start:stop])
            if len(ids) != 12 or len(set(ids)) != 12 or not all(ids):
                raise ValueError(f'{mode}: expected 12 distinct sample IDs.')
            if not samples:
                samples = ids
            if set(ids) != set(samples):
                raise ValueError('NEG and POS sample IDs differ.')
            if headers_only:
                continue
            cols = [start + ids.index(s) for s in samples]
            id_col = head.index('ID')
            for row in rows:
                if not row:
                    continue
                key = (mode, row[id_col])
                if key not in wanted:
                    continue
                if key in matrix:
                    raise ValueError(f'Duplicate metabolite: {key}')
                x = np.asarray([row[i] for i in cols], dtype=float)
                if not np.isfinite(x).all() or np.ptp(x) == 0:
                    raise ValueError(f'Missing, nonfinite or constant metabolite: {key}')
                matrix[key] = x
        finally:
            wb.close()
    if not headers_only and set(matrix) != wanted:
        raise ValueError(f'Missing metabolites: {sorted(wanted - set(matrix))[:5]}')
    return samples, matrix


def read_virus(path, samples, viruses):
    """Reorder by exact IDs only. No values are reconstructed from correlations."""
    with path.open(encoding='utf-8-sig', newline='') as f:
        rows = csv.reader(f, delimiter=',' if path.suffix.lower() == '.csv' else '\t')
        header = next(rows, [])
        if not header or header[0] != 'sample_id':
            raise ValueError('First column must be sample_id. Check TSV/CSV extension.')
        names = [A23 if v == ALIAS else v for v in header[1:]]
        if names != [A23] and (len(names) != 10 or set(names) != set(viruses)):
            raise ValueError('Supply A23 alone or all ten distinct columns as in the template.')
        values = {}
        for row in rows:
            if not row:
                continue
            if len(row) != len(header) or row[0] in values:
                raise ValueError(f'Wrong column count or duplicated ID on line {rows.line_num}.')
            values[row[0]] = row[1:]
    missing, extra = set(samples) - set(values), set(values) - set(samples)
    if missing or extra:
        raise ValueError(f'Sample mismatch. Missing {sorted(missing)}, extra {sorted(extra)}.')
    try:
        x = np.asarray([values[s] for s in samples], dtype=float)
    except ValueError as e:
        raise ValueError('Supply numeric virus abundances for every cell. No blanks.') from e
    if not np.isfinite(x).all() or (np.ptp(x, axis=0) == 0).any():
        raise ValueError('Virus values must be finite and each feature must vary.')
    return dict(zip(names, x.T))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('comparison', choices=SHEETS.keys())
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--template', action='store_true', help='Write blank sample template')
    action.add_argument('--virus', type=Path, help='Independently matched TSV or CSV')
    parser.add_argument('--all', action='store_true', help='Template for all 10 viral features')
    args = parser.parse_args()
    if args.all and not args.template:
        parser.error('--all is only for --template. Input columns determine analysis scope.')
    comp = args.comparison
    edges, viruses, wanted = read_edges(comp)
    samples, matrix = read_metabolites(comp, wanted, headers_only=args.template)
    OUT.mkdir(exist_ok=True)
    if args.template:
        names = viruses if args.all else [ALIAS]
        tag = 'all10' if args.all else 'A23'
        path = OUT / f'{comp}_{tag}_template.tsv'
        # Never overwrite a template that might have been filled by the user.
        if path.exists():
            print(f'Already exists, left unchanged: {path}')
            return
        with path.open('x', encoding='utf-8-sig', newline='') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(['sample_id', *names])
            for sample in samples:
                w.writerow([sample] + [''] * len(names))
        print(f'Blank template: {path}')
        return

    abundance = read_virus(args.virus, samples, viruses)
    tag = 'A23' if len(abundance) == 1 else 'all10'
    path = OUT / f'{comp}_{tag}_pearson.tsv'
    if path.resolve() == args.virus.resolve():
        raise ValueError('Move the input matrix to a different filename.')
    result = []
    for (v, m), (ref_r, ref_p) in edges.items():
        if v not in abundance:
            continue
        r, p = pearsonr(abundance[v], matrix[m])  # default two-sided P
        if not np.isfinite([r, p]).all():
            raise ValueError(f'Undefined Pearson test: {v}, {m}')
        result.append([comp, v, ALIAS if v == A23 else v, *m, len(samples),
                       r, p, ref_r, ref_p, r - ref_r, p - ref_p])
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['comparison', 'viral_feature_ID', 'viral_label', 'ion_mode',
                    'metabolite_feature_ID', 'n', 'pearson_r', 'p_two_sided',
                    'company_r', 'company_p', 'r_minus_company', 'p_minus_company'])
        w.writerows(result)
    print(f'{len(result)} raw Pearson tests on {len(samples)} samples: {path}')
    print(f'Max absolute difference in r: {max(abs(t[-2]) for t in result):.6g}')
    print(f'Max absolute difference in p: {max(abs(t[-1]) for t in result):.6g}')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError) as exc:
        raise SystemExit(f'Input error: {exc}')
