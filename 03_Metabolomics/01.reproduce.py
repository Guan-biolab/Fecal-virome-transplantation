"""Reconstruction for A23 Figures 3D and 7D. Not the historical script.
Uses the two original Pearson edge files and unchanged metabolite workbooks.
No sample values are inferred. Paths are relative to this package.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import false_discovery_control

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INPUT, REF, OUT = (ROOT / p for p in ('01_inputs', '02_original', '04_reproduced'))
A23 = 's_Sigmofec_virus_UA08Rod_6083'
CONTIG = 'A23_k149_1012'
STEROIDS = 'Steroids and steroid derivatives'
MET = ['ion_mode','metabolite_id']
KEY = ['viral_id'] + MET
SHEETS = {'AB':'B_vs_A', 'CD':'D_vs_C'}
PANEL = {'AB':'3D','CD':'7D'}
EXPECTED = {'AB':(11070,497,278,263,14,14,22),'CD':(9210,60,26,23,0,9,9)}
COLUMNS = ('comparison viral_feature viral_id metabolite_id ion_mode metabolite_name r p '
           'corr_q_global metabolite_q diff_p fold_change VIP Class SubClass pass_corr_global '
           'pass_metabolite_fdr pass_abs_r pass_global_dual corr_q_steroid_family pass_steroid_targeted').split()
NUMERIC = 'r p corr_q_global metabolite_q diff_p fold_change VIP corr_q_steroid_family'.split()

def require(ok, message):
    if not ok:
        raise ValueError(message)

def read_tsv(path):
    return pd.read_csv(path, sep='\t', encoding='utf-8-sig', float_precision='round_trip',
                       keep_default_na=False, na_values=[''])

def save(frame, path):
    frame.to_csv(path, index=False, sep='\t', encoding='utf-8-sig', lineterminator='\n')

def bh(series):
    """Adjust all p-values in this family at once, before any filtering."""
    x = np.asarray(series, dtype=float)
    require(np.isfinite(x).all() and ((0 <= x) & (x <= 1)).all(), 'Missing/invalid p-value')
    return false_discovery_control(x, method='bh')

def metabolite_table(comp, log):
    """Check full differential FDR within each ion mode, then use the company's FDR column."""
    use = {'ID':'metabolite_id','Name':'metabolite_name','Class':'Class','SubClass':'SubClass',
           'p-value':'diff_p','FDR':'metabolite_q','Fold change':'fold_change','VIP':'VIP'}
    frames = []
    for mode in ('NEG','POS'):
        book = openpyxl.load_workbook(INPUT / f'finished_result_{mode.lower()}.xlsx',
                                      read_only=True, data_only=True)
        try:
            sheet = book[SHEETS[comp]]
            # The source files declare a 1 x 1 used range even though data extend further.
            sheet.reset_dimensions()
            it = iter(sheet.values)
            columns = next(it)
            raw = pd.DataFrame.from_records(it, columns=columns)
        finally:
            book.close()
        dt = raw[list(use)].rename(columns=use).copy()
        dt['ion_mode'] = mode
        require(dt.metabolite_id.notna().all() and dt.metabolite_id.is_unique, 'Duplicate/missing metabolite ID')
        gap = abs(bh(dt.diff_p) - dt.metabolite_q.to_numpy(dtype=float)).max()
        require(gap < 1e-12, f'{comp} {mode}: differential BH check failed')
        log.append(f'{comp} {mode} {SHEETS[comp]}: {len(dt)} rows, maximum |BH(p) - FDR| = {gap:.3g}')
        frames.append(dt)
    return pd.concat(frames, ignore_index=True)

def analysis(comp, log):
    src = INPUT / f'{comp}.metavirus.vs.metabolism_pearson_none_p1_r0.edge.xls'
    # Tab-delimited text, even though the extension is .xls.
    raw = read_tsv(src).rename(columns={'viral_feature_ID':'viral_id','metabolite_feature_ID':'metabolite_id',
                                        'signed_Pearson_r':'r','pvalue':'p'})
    d = raw[KEY + ['r','p']].copy()
    require(not d.isna().any().any() and not d.duplicated(KEY).any(), f'{comp}: incomplete/duplicate test')
    require(d.r.abs().le(1).all(), 'Invalid r')
    require(d.viral_id.nunique()==10 and A23 in set(d.viral_id) and
            d.groupby(MET).size().eq(10).all() and len(d)==EXPECTED[comp][0],
            f'{comp}: unexpected test family')
    d['comparison'] = comp
    d['viral_feature'] = d.viral_id.map(lambda x: CONTIG if x==A23 else
          x.removeprefix('s_').replace('_',' ').replace('UA24 2329','UA24_2329') + ' (database annotation)')
    # Global means all supplied tests in one comparison, pooling both ion modes.
    d['corr_q_global'] = bh(d.p)
    # IDs can occur in both modes. Do not drop duplicate bare IDs.
    d = d.merge(metabolite_table(comp, log), how='left', on=MET,
                validate='many_to_one', sort=False, indicator=True)
    require(d['_merge'].eq('both').all(), f'{comp}: missing metabolite row')
    family = d.Class.eq(STEROIDS)
    require(family.sum()==210 and len(d.loc[family,MET].drop_duplicates())==21, 'Unexpected steroid family')
    # The secondary family includes all 10 viral features and was examined post hoc.
    d['corr_q_steroid_family'] = np.nan
    d.loc[family,'corr_q_steroid_family'] = bh(d.loc[family,'p'])
    d['pass_corr_global'] = d.corr_q_global.lt(0.05)
    d['pass_metabolite_fdr'] = d.metabolite_q.lt(0.05)
    d['pass_abs_r'] = d.r.abs().gt(0.7)
    common = d.pass_metabolite_fdr & d.pass_abs_r
    d['pass_global_dual'] = common & d.pass_corr_global
    d['pass_steroid_targeted'] = common & family & d.corr_q_steroid_family.lt(0.05)
    return d[COLUMNS].copy()

def same_table(d, ref, keys, label, log):
    """Compare by IDs, never by row position. Family q outside the class stays blank."""
    require(not d.duplicated(keys).any() and not ref.duplicated(keys).any(), label+' duplicate keys')
    a,b = [t.set_index(keys).sort_index() for t in (d,ref)]
    require(a.index.equals(b.index), label+' key disagreement')
    for col in b.columns:
        if col in NUMERIC:
            np.testing.assert_allclose(a[col].astype(float), b[col].astype(float),
                    rtol=1e-12, atol=1e-14, equal_nan=True, err_msg=label+' '+col)
        else:
            left = a[col].where(a[col].notna(),'').astype(str)
            right = b[col].where(b[col].notna(),'').astype(str)
            require(left.equals(right), label+' disagreement in '+col)
    log.append(f'PASS {label}: {len(b)} unique keys, {len(ref.columns)} fields.')

def display(d, comp):
    """Use keys and labels in layout.tsv to recover the visual selection."""
    layout = read_tsv(HERE/'layout.tsv')
    sel = layout.loc[layout.panel.eq(PANEL[comp]), MET+['display_label']].copy()
    a = d[d.viral_id.eq(A23)]
    if comp=='AB':
        passed = a[a.pass_global_dual]
        all_steroids = passed[passed.Class.eq(STEROIDS)]
        # The eight non-steroids were selected for display, not by ranking p-values.
        extra = passed[~passed.Class.eq(STEROIDS)].merge(sel[MET],on=MET,validate='one_to_one')
        require(len(extra)==8, 'Unexpected non-steroid selection')
        final = pd.concat([all_steroids, extra],ignore_index=True)
    else:
        final = a[a.pass_steroid_targeted]
    out = sel.merge(final,how='outer',on=MET,validate='one_to_one',indicator=True)
    require(out._merge.eq('both').all() and out.r.gt(0).all(), 'Figure and filters disagree')
    out = sel.merge(final, how='left',on=MET,validate='one_to_one',sort=False)
    out.insert(0,'panel','Figure '+PANEL[comp])
    return out

def verify(d, plotted, comp, log, book):
    hist = read_tsv(REF/f'{comp}_full10virus_correlations_with_FDR.tsv')
    same_table(d,hist,KEY,comp+' archived full TSV',log)
    for name,frame in [(f'{comp}_all{len(d)}',d),(f'{comp}_steroid_all210',d[d.Class.eq(STEROIDS)]),
                       ('Fig'+PANEL[comp]+'_edges',plotted)]:
        it=iter(book[name].values)
        head=next(it)
        ref=pd.DataFrame.from_records(it,columns=head)
        same_table(frame,ref,KEY,'Supplementary Data 1 / '+name,log)
    saved=read_tsv(REF/'figures'/'plotted_edges.tsv')
    saved=saved.loc[saved.panel.eq('Figure '+PANEL[comp])].drop(columns='selection_basis')
    same_table(plotted,saved,MET,'plotted_edges.tsv / '+PANEL[comp],log)

def compare_screens(d, plotted, comp):
    """A manual crosswalk for the two supplied WebP labels, independent of the test filters."""
    mapping = read_tsv(HERE/'screenshot_mapping.tsv')
    mapping = mapping[mapping.comparison.eq(comp)].copy()
    cross = mapping.merge(plotted[MET+['display_label']], on=MET, how='outer', validate='one_to_one')
    cross['comparison']=comp
    cross['in_screenshot']=cross['screenshot_label'].notna()
    cross['in_verified_figure']=cross['display_label'].notna()
    cross = cross.merge(d[d.viral_id.eq(A23)].drop(columns='comparison'),on=MET,
                        how='left',validate='one_to_one')
    require(cross.r.notna().all(), 'Unmatched screenshot candidate')
    cross['status'] = np.select([cross.in_screenshot & cross.in_verified_figure,
                         ~cross.in_screenshot, cross.pass_global_dual],
                        ['两版均有','仅最终图有','仅截图有，候选对应行通过全局筛选但未选入最终图'],
                        default='仅截图有，候选对应行未通过全局筛选')
    cross['order'] = cross['order'].astype('Int64')
    cross = cross.sort_values('order',na_position='last')
    return cross[['comparison','order','screenshot_label','display_label','status','mapping_note',
                  'ion_mode','metabolite_id','metabolite_name','r','p','corr_q_global',
                  'corr_q_steroid_family','metabolite_q','pass_abs_r','pass_global_dual','pass_steroid_targeted']]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-reference',action='store_true',help='Do not read 02_original')
    parser.add_argument('--no-plot',action='store_true',help='Generate tables only')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    (OUT/'verification.txt').unlink(missing_ok=True)
    results, edges, checks, stats = {}, [], [], []
    log=['Reconstructed workflow. Pearson r and raw p are supplied by the company.',
         'Full TSV and workbook comparisons use rtol=1e-12 and atol=1e-14 for numeric fields.']
    book = None if args.skip_reference else openpyxl.load_workbook(
        REF/'Supplementary Data 1.xlsx',read_only=True,data_only=True)
    if book is None:
        log.append('Historical output checks skipped by request.')
    try:
        for comp in ('AB','CD'):
            print(f'Processing {comp} ...',flush=True)
            d = analysis(comp,log)
            a = d[d.viral_id.eq(A23)]
            plotted = display(d,comp)
            counts=(len(d),d.pass_corr_global.sum(),d.pass_global_dual.sum(),a.pass_global_dual.sum(),
                    (a.pass_global_dual & a.Class.eq(STEROIDS)).sum(),a.pass_steroid_targeted.sum(),len(plotted))
            require(counts==EXPECTED[comp], f'{comp}: unexpected counts {counts}')
            if book is not None:
                verify(d,plotted,comp,log,book)
            results[comp]=a
            edges.append(plotted)
            checks.append(compare_screens(d,plotted,comp))
            stats.append([comp,*counts])
            save(d, OUT/f'{comp}_all.tsv')
            save(a, OUT/f'{comp}_A23.tsv')
            save(plotted, OUT/f'Fig{PANEL[comp]}_edges.tsv')
            print(comp, *counts)
    finally:
        if book is not None:
            book.close()
    for flag,tag,expected in [('pass_global_dual','global',11),('pass_steroid_targeted','posthoc',9)]:
        common = results['AB'].loc[lambda t:t[flag]].merge(results['CD'].loc[lambda t:t[flag]],
                  on=MET,suffixes=('_AB','_CD'),validate='one_to_one')
        require(len(common)==expected, f'{tag}: unexpected overlap')
        log.append(f'PASS A23 overlap by ion mode and ID / {tag}: {len(common)}')
        save(common,OUT/f'A23_shared_{tag}.tsv')
    summary=pd.DataFrame(stats,columns=['comparison','tests','corr_q_lt_0.05','global_all_filters',
          'A23_global','A23_steroid_global','A23_steroid_posthoc','plotted'])
    save(summary,OUT/'summary.tsv')
    save(pd.concat(checks, ignore_index=True),OUT/'screenshot_check.tsv')
    all_edges=pd.concat(edges,ignore_index=True)
    save(all_edges,OUT/'plotted_edges_recomputed.tsv')
    if not args.no_plot:
        from plot_networks import plot_all
        plot_all(all_edges,OUT/'plots')
        log.append('Redrew 3D and 7D using verified edge membership and recovered layout.')
    (OUT/'verification.txt').write_text('\n'.join(log)+'\n',encoding='utf-8')
    print('\n'.join(log))

if __name__=='__main__':
    main()
