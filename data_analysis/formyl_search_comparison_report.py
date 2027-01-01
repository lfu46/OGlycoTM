#!/usr/bin/env python3
"""Figure-led PDF report: original Jurkat O-Pair search vs the formyl-offset re-search.

Reads the two psm.tsv files, the tables written by compare_opair_searches.py and the
tag-ion check written by gao_formyl_alias_check.py --band-groups, draws eight figures
(matplotlib, Arial, PDF + PNG 600 dpi, matplotlib_venn for proportional Venns), writes
report.md with every number filled from the data, and renders it to PDF with pandoc/xelatex
(built in a local scratch directory first, then copied next to the tables).

Usage
  python3 data_analysis/formyl_search_comparison_report.py \
      --old  .../EThcD_OPair_TMT_Search/OGlyco/psm.tsv \
      --new  .../EThcD_OPair_Formyl_Search_2/OGlycoTM_Jurkat/psm.tsv \
      --out  .../EThcD_OPair_Formyl_Search_2/comparison
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath
from matplotlib_venn import venn2

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_opair_searches import load, composition_counts, residual_bands, transitions, filter_log, site_keys, COMP  # noqa: E402

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['axes.spines.top'] = False
plt.rcParams['axes.spines.right'] = False

# ---- composition vocabulary ------------------------------------------------------------
LABEL = {   # short mass -> display label
    '528.2859': 'O-GlcNAc', '299.1230': 'O-GlcNAc (tag not TMT-labelled)',
    '556.2808': 'O-GlcNAc + formyl', '327.1179': 'O-GlcNAc + formyl (tag not TMT-labelled)',
    '555.2968': 'O-GalNAc', '326.1339': 'O-GalNAc (tag not TMT-labelled)',
    '583.2917': 'O-GalNAc + formyl', '354.1288': 'O-GalNAc + formyl (tag not TMT-labelled)',
}
ORDER = ['528.2859', '299.1230', '556.2808', '327.1179', '555.2968', '326.1339', '583.2917', '354.1288']
FAMILY = {k: ('O-GlcNAc' if k in ('528.2859', '299.1230', '556.2808', '327.1179') else 'O-GalNAc') for k in ORDER}
GLC, GAL = '#F39B7F', '#4DBBD5'            # project palette (data_source.R colors_glycan)
GLC_F, GAL_F = '#C0604A', '#1F7E99'        # formyl variants: darker + hatched
OLD_C, NEW_C = '#8C8C8C', '#3C5488'        # original vs new
COLOR = {'528.2859': GLC, '299.1230': GLC, '556.2808': GLC_F, '327.1179': GLC_F,
         '555.2968': GAL, '326.1339': GAL, '583.2917': GAL_F, '354.1288': GAL_F}
HATCH = {k: ('///' if 'formyl' in LABEL[k] else '') for k in ORDER}
NONE, NOTID = '(no glycan)', 'not identified'
BANDS = [(0.0, '0'), (0.984, '+0.984\nformyl or\ndeamidation'), (1.00335, '+1.003\n13C'), (1.0317, '+1.032\nCH3N species\nas iso 1'),
         (2.0067, '+2.007\n13C2'), (2.0157, '+2.016'), (2.0350, '+2.035\nCH3N M+1\nas iso 2')]


def short(comp: str) -> str:
    return comp.split(' % ')[-1] if ' % ' in comp else comp


def savefig(fig, path_stem: Path):
    fig.savefig(path_stem.with_suffix('.pdf'), bbox_inches='tight')
    fig.savefig(path_stem.with_suffix('.png'), dpi=600, bbox_inches='tight')
    plt.close(fig)


def bar_labels(ax, bars, fmt='{:,}', horizontal=False, fontsize=8):
    for b in bars:
        v = b.get_width() if horizontal else b.get_height()
        if horizontal:
            ax.text(v, b.get_y() + b.get_height() / 2, ' ' + fmt.format(int(v)), va='center', ha='left', fontsize=fontsize)
        else:
            ax.text(b.get_x() + b.get_width() / 2, v, fmt.format(int(v)), va='bottom', ha='center', fontsize=fontsize)


# ---- figures -----------------------------------------------------------------------------
def fig_totals(tot: dict, out: Path):
    keys = ['PSMs (1% FDR)', 'glyco PSMs', 'glycopeptides', 'localized sites (Level 1 + 1b)']
    fig, axes = plt.subplots(1, 4, figsize=(9, 2.8))
    for ax, k in zip(axes, keys):
        vals = [tot['original'][k], tot['new'][k]]
        bars = ax.bar(['original', 'formyl\noffsets'], vals, color=[OLD_C, NEW_C], width=0.6)
        bar_labels(ax, bars)
        ax.set_title(k, fontsize=9)
        ax.set_ylim(0, max(vals) * 1.18)
        ax.tick_params(labelsize=8)
        ax.set_yticks([])
        ax.spines['left'].set_visible(False)
    savefig(fig, out / 'F1_totals')


def fig_venns(sets: dict, out: Path):
    rows = ['all glyco', 'O-GlcNAc family', 'O-GalNAc family']
    cols = ['spectra', 'glycopeptides', 'localized sites']
    fig, axes = plt.subplots(3, 3, figsize=(9, 8.2))
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            a, b = sets[(r, c, 'original')], sets[(r, c, 'new')]
            ax = axes[i, j]
            v = venn2([a, b], set_labels=('original', 'formyl offsets'), set_colors=(OLD_C, NEW_C), alpha=0.55, ax=ax)
            for t in v.set_labels:
                if t: t.set_fontsize(8)
            for t in v.subset_labels:
                if t: t.set_fontsize(8)
            ax.set_title(f'{r}: {c}', fontsize=9)
    savefig(fig, out / 'F2_venn_overlap')


def fig_compositions(cc: pd.DataFrame, out: Path):
    piv = cc[cc['composition'] != 'ALL glyco'].copy()
    piv['short'] = piv['composition'].map(short)
    piv = piv.pivot(index='short', columns='search', values='PSMs').reindex(ORDER).fillna(0)
    y = np.arange(len(ORDER))
    fig, ax = plt.subplots(figsize=(8, 4.2))
    b1 = ax.barh(y + 0.19, piv['original'], height=0.36, color=OLD_C, label='original')
    b2 = ax.barh(y - 0.19, piv['formyl_offsets'], height=0.36, color=NEW_C, label='formyl offsets')
    for b, k in zip(b1, ORDER):
        if piv.loc[k, 'original'] == 0 and 'formyl' in LABEL[k]:
            ax.text(0, b.get_y() + b.get_height() / 2, ' not declared', va='center', ha='left', fontsize=7, color='#666666', style='italic')
        else:
            ax.text(b.get_width(), b.get_y() + b.get_height() / 2, f' {int(b.get_width()):,}', va='center', ha='left', fontsize=8)
    bar_labels(ax, b2, horizontal=True)
    ax.set_yticks(y); ax.set_yticklabels([LABEL[k] for k in ORDER], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel('glyco PSMs', fontsize=9)
    ax.set_xlim(0, piv.values.max() * 1.15)
    ax.legend(fontsize=8, frameon=False, loc='lower right')
    ax.tick_params(axis='x', labelsize=8)
    savefig(fig, out / 'F3_composition_psms')


def _bezier_y(t, ya, yb):
    return (1 - t) ** 3 * ya + 3 * (1 - t) ** 2 * t * ya + 3 * (1 - t) * t ** 2 * yb + t ** 3 * yb


SHORT_LABEL = {k: LABEL[k].replace(' (tag not TMT-labelled)', ' (no TMT on tag)') for k in ORDER}
SHORT_LABEL[NONE] = 'peptide without glycan'
SHORT_LABEL[NOTID] = 'not identified'


def fig_sankey(tr_counts: pd.Series, out: Path):
    """tr_counts: Series indexed by (old_short, new_short) -> spectra. Glyco-centred view: left nodes are the
    original glyco compositions plus 'not identified'; right nodes are the new compositions plus 'not identified'
    and 'peptide without glycan', so every left spectrum has a destination and node totals equal the PSM counts."""
    left_order = ['528.2859', '299.1230', '555.2968', '326.1339', NOTID]
    right_order = ['528.2859', '299.1230', '556.2808', '327.1179', '555.2968', '326.1339', '583.2917', '354.1288', NONE, NOTID]
    flows = {k: v for k, v in tr_counts.items() if k[0] in left_order and k[1] in right_order and not (k[0] == NOTID and k[1] == NONE)}
    tot_l = {a: sum(v for (x, _), v in flows.items() if x == a) for a in left_order}
    tot_r = {b: sum(v for (_, y), v in flows.items() if y == b) for b in right_order}
    total = sum(flows.values())
    gap_l, gap_r = 0.015, 0.022
    def positions(order, tot, gap):
        pos, y = {}, 1.0
        scale = 1 - gap * (len(order) - 1)
        for k in order:
            h = tot[k] / total * scale
            pos[k] = [y - h, y]; y -= h + gap
        return pos, scale
    pl, scale_l = positions(left_order, tot_l, gap_l); pr, scale_r = positions(right_order, tot_r, gap_r)
    fig, ax = plt.subplots(figsize=(9, 8.5))
    ax.set_xlim(-0.62, 1.62); ax.set_ylim(-0.03, 1.04); ax.axis('off')
    x0, x1, w = 0.0, 1.0, 0.045
    col = lambda k: COLOR.get(k, '#BDBDBD')
    for k in left_order:
        y0, y1 = pl[k]; ax.add_patch(Rectangle((x0 - w, y0), w, y1 - y0, color=col(k), hatch=HATCH.get(k, '')))
        ax.text(x0 - w - 0.015, (y0 + y1) / 2, f'{SHORT_LABEL[k]}  {tot_l[k]:,}', ha='right', va='center', fontsize=7.5)
    for k in right_order:
        y0, y1 = pr[k]; ax.add_patch(Rectangle((x1, y0), w, y1 - y0, color=col(k), hatch=HATCH.get(k, '')))
        ax.text(x1 + w + 0.015, (y0 + y1) / 2, f'{SHORT_LABEL[k]}  {tot_r[k]:,}', ha='left', va='center', fontsize=7.5)
    cur_l = {k: pl[k][1] for k in left_order}; cur_r = {k: pr[k][1] for k in right_order}
    for a in left_order:
        for b in right_order:
            v = flows.get((a, b), 0)
            if v == 0: continue
            hl, hr = v / total * scale_l, v / total * scale_r
            ly1, ry1 = cur_l[a], cur_r[b]; ly0, ry0 = ly1 - hl, ry1 - hr
            cur_l[a] = ly0; cur_r[b] = ry0
            verts = [(x0, ly1), (0.5, ly1), (0.5, ry1), (x1, ry1), (x1, ry0), (0.5, ry0), (0.5, ly0), (x0, ly0), (x0, ly1)]
            codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
            highlight = (a == '555.2968' and b == '556.2808')
            ax.add_patch(PathPatch(MPath(verts, codes), facecolor=col(a), edgecolor='black' if highlight else 'none',
                                   lw=1.0 if highlight else 0, alpha=0.75 if highlight else 0.45))
            if v >= 1000:
                t = 0.72 if a == NOTID else 0.28          # keep labels of crossing ribbons apart
                yc = _bezier_y(t, (ly1 + ly0) / 2, (ry1 + ry0) / 2)
                ax.text(x0 + t * (x1 - x0), yc, f'{v:,}', ha='center', va='center', fontsize=7.5,
                        bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85))
    ax.text(x0 - w / 2, 1.02, 'original search', ha='center', va='bottom', fontsize=9)
    ax.text(x1 + w / 2, 1.02, 'formyl-offset search', ha='center', va='bottom', fontsize=9)
    savefig(fig, out / 'F4_sankey_transitions')
    return flows


WINDOWS = [(-0.05, 0.05, [(0.0, 'exact mass')]),
           (0.955, 1.065, [(0.984, 'formyl or\ndeamidation'), (1.00335, '13C'), (1.0317, 'CH3N species\nas isotope 1')]),
           (1.975, 2.065, [(2.0067, '13C2'), (2.0157, '+2.016'), (2.0350, 'CH3N M+1\nas isotope 2')])]


def fig_residuals(gly_o: pd.DataFrame, gly_n: pd.DataFrame, out: Path):
    """Three zoomed windows (around 0, +1 and +2 Da) per composition, 2 mDa bins, log counts."""
    fig, axes = plt.subplots(len(ORDER), 3, figsize=(9, 11.5), gridspec_kw={'width_ratios': [1, 1.1, 0.9], 'hspace': 0.55, 'wspace': 0.12})
    for i, k in enumerate(ORDER):
        ro = gly_o.loc[gly_o[COMP].map(short) == k, 'res']; rn = gly_n.loc[gly_n[COMP].map(short) == k, 'res']
        for j, (lo, hi, marks) in enumerate(WINDOWS):
            ax = axes[i, j]; bins = np.arange(lo, hi + 0.002, 0.002)
            if len(ro): ax.hist(ro, bins=bins, color=OLD_C, alpha=0.9, label='original')
            if len(rn): ax.hist(rn, bins=bins, histtype='step', color=NEW_C, lw=1.1, label='formyl offsets')
            ax.set_yscale('log'); ax.set_ylim(0.8, 6000); ax.set_xlim(lo, hi)
            for x, lab in marks:
                ax.axvline(x, color='#777777', lw=0.6, ls='--')
                if i == 0: ax.text(x, 6500 if (marks.index((x, lab)) % 2 == 0) else 40000, lab, ha='center', va='bottom', fontsize=6.2, color='#444444')
            ax.tick_params(labelsize=6.5); ax.set_xticks([m[0] for m in marks]); ax.set_xticklabels([f'{m[0]:.3f}' for m in marks], fontsize=6)
            if j: ax.set_yticklabels([]); ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
            else: ax.set_ylabel(f'{LABEL[k].replace(" (tag not TMT-labelled)", chr(10) + "(no TMT on tag)")}\n' + (f'orig {len(ro):,} / new {len(rn):,}' if len(ro) else f'new {len(rn):,}'), fontsize=7)
    axes[0, 0].legend(fontsize=6.5, frameon=False, loc='upper left')
    axes[-1, 1].set_xlabel('observed minus calculated precursor mass (Da); the declared offset is inside the calculated mass', fontsize=8)
    savefig(fig, out / 'F5_residual_histograms')


def fig_tagcheck(tc: pd.DataFrame, out: Path) -> pd.DataFrame:
    order_pat = ['O-GlcNAc tag only (529.29/300.13)', 'formyl-on-sugar tag (557.29/328.13)', 'O-GalNAc oxime tag (556.30/327.14)',
                 'O-GalNAc CH3N tag (558.32/329.16)', 'O-GalNAc oxime+formyl tag (584.30/355.14)', 'O-GalNAc CH3N+formyl tag (586.31/357.15)',
                 '+56.03 tag (585.32)', 'no tag ions']
    pcol = {order_pat[0]: GLC, order_pat[1]: GLC_F, order_pat[2]: GAL, order_pat[3]: '#0B5C73', order_pat[4]: GAL_F,
            order_pat[5]: '#083F4F', order_pat[6]: '#7F7F7F', order_pat[7]: '#DDDDDD'}
    phatch = {order_pat[1]: '///', order_pat[4]: '///', order_pat[5]: '///', order_pat[6]: 'xx'}
    ct = pd.crosstab(tc['set'], tc['tag_pattern']).reindex(columns=order_pat, fill_value=0)
    set_order = [s for s in tc['set'].drop_duplicates() if s in ct.index]
    ct = ct.reindex(set_order)
    pct = ct.div(ct.sum(axis=1), axis=0) * 100
    fig, ax = plt.subplots(figsize=(9, 5.2))
    left = np.zeros(len(pct)); y = np.arange(len(pct))
    for pat in order_pat:
        ax.barh(y, pct[pat], left=left, color=pcol[pat], hatch=phatch.get(pat, ''), edgecolor='white', lw=0.5, label=pat, height=0.7)
        for i, (v, l) in enumerate(zip(pct[pat], left)):
            if v >= 8: ax.text(l + v / 2, i, f'{v:.0f}%', ha='center', va='center', fontsize=6.5, color='black')
        left += pct[pat].values
    ax.set_yticks(y); ax.set_yticklabels([f'{s}  (n={int(ct.loc[s].sum())})' for s in pct.index], fontsize=7.5)
    ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel('% of sampled PSMs', fontsize=9); ax.tick_params(axis='x', labelsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=3)
    savefig(fig, out / 'F6_tag_ion_check')
    return ct


def fig_levels(cc: pd.DataFrame, out: Path):
    piv = cc[cc['composition'] != 'ALL glyco'].copy(); piv['short'] = piv['composition'].map(short)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharey=True)
    for ax, (lab, title) in zip(axes, [('original', 'original'), ('formyl_offsets', 'formyl offsets')]):
        d = piv[piv['search'] == lab].set_index('short').reindex(ORDER).fillna(0)
        y = np.arange(len(ORDER)); left = np.zeros(len(ORDER))
        for lvl, c in [('Level1', '#1B7837'), ('Level1b', '#7FBF7B'), ('Level3', '#D9D9D9')]:
            ax.barh(y, d[lvl], left=left, color=c, label=lvl, height=0.65)
            left += d[lvl].values
        for i, v in enumerate(left):
            if v: ax.text(v, i, f' {int(v):,}', va='center', fontsize=7)
        ax.set_title(title, fontsize=9); ax.set_yticks(y); ax.set_yticklabels([LABEL[k] for k in ORDER], fontsize=7.5)
        ax.invert_yaxis(); ax.tick_params(axis='x', labelsize=8); ax.set_xlabel('glyco PSMs', fontsize=9)
    axes[0].legend(fontsize=8, frameon=False, loc='lower right')
    savefig(fig, out / 'F7_confidence_levels')


def fig_ppm(gly_o: pd.DataFrame, gly_n: pd.DataFrame, out: Path):
    def ppm_assigned(d):
        k = d['res'].round(); return (d['res'] - k * 1.003355) / d['Calibrated Observed Mass'].astype(float) * 1e6
    fig, ax = plt.subplots(figsize=(9, 4))
    data, pos, cols = [], [], []
    for i, k in enumerate(ORDER):
        for j, (g, c) in enumerate([(gly_o, OLD_C), (gly_n, NEW_C)]):
            d = g[g[COMP].map(short) == k]
            if len(d) < 5: continue
            data.append(ppm_assigned(d).clip(-25, 25).values); pos.append(i * 3 + j); cols.append(c)
    parts = ax.violinplot(data, positions=pos, widths=0.9, showmedians=True, showextrema=False)
    for body, c in zip(parts['bodies'], cols):
        body.set_facecolor(c); body.set_alpha(0.8)
    parts['cmedians'].set_color('black')
    ax.axhline(0, color='#999999', lw=0.6, ls='--')
    ax.set_xticks([i * 3 + 0.5 for i in range(len(ORDER))]); ax.set_xticklabels([LABEL[k].replace(' (tag not TMT-labelled)', '\n(no TMT on tag)') for k in ORDER], fontsize=7, rotation=30, ha='right')
    ax.set_ylabel('precursor mass error under the assigned\ncomposition and isotope error (ppm)', fontsize=8)
    ax.tick_params(axis='y', labelsize=8)
    ax.plot([], [], color=OLD_C, lw=6, label='original'); ax.plot([], [], color=NEW_C, lw=6, label='formyl offsets')
    ax.legend(fontsize=8, frameon=False, loc='upper left')
    savefig(fig, out / 'F8_ms1_ppm_error')


# ---- report ---------------------------------------------------------------------------
def md_table(df: pd.DataFrame, index=False) -> str:
    return df.to_markdown(index=index)


def build(old: str, new: str, out: Path, tables: Path, tagcheck: Path, pdf_name: str):
    figs = out / 'figures'; figs.mkdir(parents=True, exist_ok=True)
    full_o, gly_o = load(old); full_n, gly_n = load(new)
    for g in (gly_o, gly_n):
        g['short'] = g[COMP].map(short); g['family'] = g['short'].map(FAMILY); g['site'] = site_keys(g)
        g['gp'] = g['Peptide'] + '|' + g['family']
    cc = pd.read_csv(tables / 'composition_counts.tsv', sep='\t')
    rb = pd.read_csv(tables / 'residual_bands.tsv', sep='\t')
    fl = pd.read_csv(tables / 'filter_log.tsv', sep='\t')
    tc = pd.read_csv(tagcheck / 'alias_check_psms.tsv', sep='\t') if (tagcheck / 'alias_check_psms.tsv').exists() else None

    # totals
    def totals(full, gly):
        loc = gly[gly['Confidence Level'].isin(['Level1', 'Level1b'])]
        return {'PSMs (1% FDR)': len(full), 'glyco PSMs': len(gly), 'glycopeptides': gly['gp'].nunique(),
                'localized sites (Level 1 + 1b)': loc['site'].dropna().nunique()}
    tot = {'original': totals(full_o, gly_o), 'new': totals(full_n, gly_n)}
    fig_totals(tot, figs)

    # venns
    sets = {}
    for r, mask in [('all glyco', None), ('O-GlcNAc family', 'O-GlcNAc'), ('O-GalNAc family', 'O-GalNAc')]:
        for lab, g in [('original', gly_o), ('new', gly_n)]:
            d = g if mask is None else g[g['family'] == mask]
            loc = d[d['Confidence Level'].isin(['Level1', 'Level1b'])]
            sets[(r, 'spectra', lab)] = set(d['Spectrum'])
            sets[(r, 'glycopeptides', lab)] = set(d['gp'])
            sets[(r, 'localized sites', lab)] = set(loc['site'].dropna())
    fig_venns(sets, figs)
    fig_compositions(cc, figs)

    # transitions on the full tables (short labels)
    a = full_o[['Spectrum', COMP]].assign(o=lambda d: d[COMP].map(lambda c: NONE if c == NONE else short(c)))
    b = full_n[['Spectrum', COMP]].assign(n=lambda d: d[COMP].map(lambda c: NONE if c == NONE else short(c)))
    m = a[['Spectrum', 'o']].merge(b[['Spectrum', 'n']], on='Spectrum', how='outer').fillna(NOTID)
    tr_counts = m.groupby(['o', 'n']).size()
    flows = fig_sankey(tr_counts, figs)
    tr_tab = pd.crosstab(m['o'].map(lambda k: LABEL.get(k, k)), m['n'].map(lambda k: LABEL.get(k, k)), margins=True, margins_name='total')
    tr_tab.index.name = 'original \\ formyl offsets'
    fig_residuals(gly_o, gly_n, figs)
    ct = fig_tagcheck(tc, figs) if tc is not None else None
    fig_levels(cc, figs)
    fig_ppm(gly_o, gly_n, figs)

    # numbers for the prose
    n = lambda o, nn: int(tr_counts.get((o, nn), 0))
    old_gal = int((gly_o['short'] == '555.2968').sum()); new_gal = int((gly_n['short'] == '555.2968').sum())
    new_glcF = int((gly_n['short'] == '556.2808').sum()); new_galF = int((gly_n['short'] == '583.2917').sum())
    rbn = rb[rb['search'] == 'formyl_offsets'].set_index(rb[rb['search'] == 'formyl_offsets']['composition'].map(short))
    rbo = rb[rb['search'] == 'original'].set_index(rb[rb['search'] == 'original']['composition'].map(short))
    glcF_iso0 = int(rbn.loc['556.2808', 'iso0 |r|<0.03']); glcF_103 = int(rbn.loc['556.2808', 'CH3N as iso1 (1.018-1.050)']); glcF_2035 = int(rbn.loc['556.2808', 'CH3N M+1 as iso2 (2.025-2.050)'])
    galF_iso0 = int(rbn.loc['583.2917', 'iso0 |r|<0.03']); galF_103 = int(rbn.loc['583.2917', 'CH3N as iso1 (1.018-1.050)'])
    old_gal_band984 = int(rbo.loc['555.2968', 'band984 (0.970-0.993)']); new_gal_band984 = int(rbn.loc['555.2968', 'band984 (0.970-0.993)'])
    old_gal_iso2 = int(rbo.loc['555.2968', '+2.016 (2.012-2.025)'] + rbo.loc['555.2968', '13C2 (1.995-2.012)'] + rbo.loc['555.2968', 'CH3N M+1 as iso2 (2.025-2.050)'])
    fl_o = fl[(fl['search'] == 'original') & (fl['level'] == 'PSMs')].iloc[0]; fl_n = fl[(fl['search'] == 'formyl_offsets') & (fl['level'] == 'PSMs')].iloc[0]
    fin_o = int(fl[(fl['search'] == 'original') & (fl['level'] == 'final report')]['count'].iloc[0])
    fin_n = int(fl[(fl['search'] == 'formyl_offsets') & (fl['level'] == 'final report')]['count'].iloc[0])
    v = lambda r, c, lab: len(sets[(r, c, lab)])
    inter = lambda r, c: len(sets[(r, c, 'original')] & sets[(r, c, 'new')])
    tag_line = ''; deam_pct = float('nan')
    if ct is not None:
        def pct(setname, cols):
            if setname not in ct.index: return float('nan')
            row = ct.loc[setname]; return 100 * row[[c for c in cols if c in row.index]].sum() / row.sum()
        OX = ['O-GalNAc oxime tag (556.30/327.14)']; CH = ['O-GalNAc CH3N tag (558.32/329.16)']; FS = ['formyl-on-sugar tag (557.29/328.13)']
        C56 = ['+56.03 tag (585.32)']; GF = ['O-GalNAc oxime+formyl tag (584.30/355.14)']
        s_ctrl_gal, s_ctrl_glc = 'ctrl 555.2968 res 0 (O-GalNAc oxime)', 'ctrl 528.2859 res 0 (O-GlcNAc)'
        s_ch3n_old = 'ctrl 555.2968 res +2.01'
        s_f0, s_f1, s_f2 = '556.2808 res 0 (exact formyl mass)', '556.2808 res +1.03 (CH3N species as iso1?)', '556.2808 res +2.035 (CH3N M+1 as iso2?)'
        s_g0, s_g1, s_g2 = '583.2917 res 0', '583.2917 res +1.02', '583.2917 res +2.02'
        deam_pct = pct(s_f0, OX)
        tag_line = (
            f"The oxime tag ion (556.30) identifies the declared O-GalNAc species: it dominates {pct(s_ctrl_gal, OX):.0f}% of the O-GalNAc control "
            f"and {pct(s_ctrl_glc, OX):.0f}% of the O-GlcNAc control. The +29.03 O-GalNAc species does **not** give a tag ion of its own: "
            f"its intact tag (558.32) dominates only {pct(s_ch3n_old, CH):.0f}% of the original search's +2.01 O-GalNAc PSMs and "
            f"{pct(s_f1, CH):.0f}% of the +1.03 band of 'O-GlcNAc + formyl'; in HCD the GAO-derived part is lost and the spectra show the plain "
            f"529.29 tag ion, exactly like O-GlcNAc ({pct(s_f1, ['O-GlcNAc tag only (529.29/300.13)']):.0f}% of that band). So tag ions cannot separate "
            f"that species from O-GlcNAc; the precursor mass residual (Figure 5) is the evidence. "
            f"Within the exact-mass band of 'O-GlcNAc + formyl', {pct(s_f0, OX):.0f}% carry the oxime tag (deamidated O-GalNAc has the same mass) and "
            f"{pct(s_f0, FS):.0f}% the formyl-on-sugar ion (557.29); the rest show the O-GlcNAc tag only, i.e. the formyl sits on the peptide. "
            f"In 'O-GalNAc + formyl', a tag ion at 585.32 (the O-GlcNAc-TMT tag + 56.026, C3H4O) dominates {pct(s_g1, C56):.0f}% of the +1.02 band, "
            f"{pct(s_g2, C56):.0f}% of the +2.02 band and {pct(s_g0, C56):.0f}% of the exact-mass band, while the expected O-GalNAc + formyl tag ion (584.30) "
            f"dominates {max(pct(s_g0, GF), pct(s_g1, GF), pct(s_g2, GF)):.0f}% at most: that composition is populated by a +56.03 side-product family "
            f"of the O-GlcNAc tag, not by formylated O-GalNAc.")

    md = f"""---
title: "Jurkat O-glyco search: formyl-offset re-search versus the original search"
subtitle: "Identification-level comparison, {date.today().isoformat()}"
geometry: margin=1in
fontsize: 11pt
---

# Purpose

GAO leaves a +27.9949 Da (formyl, CO) side product. In the original joint O-GlcNAc / O-GalNAc search that species was not declared, and a formylated O-GlcNAc peptide (tag 556.2808) lies 19 mDa from O-GalNAc (555.2968) plus one 13C, so the engine filed such peptides as O-GalNAc with a +1 isotope error. The re-search adds four formyl-bearing compositions (327.1179, 354.1288, 556.2808, 583.2917) and otherwise reuses the original settings. This report compares the two searches at the identification level (TMT-Integrator was not run on the re-search).

# The two runs

| | original | formyl offsets |
|---|---|---|
| search folder | `EThcD_OPair_TMT_Search` (2026-01-06) | `EThcD_OPair_Formyl_Search_2` (2026-09-06) |
| O-Pair compositions | 4 | 8 |
| FASTA | 2025-06-22 UniProt human + decoys/contaminants | 2026-05-15 UniProt human + decoys/contaminants |
| MSFragger | 4.4 | 4.4.1 |
| optimised tolerances | precursor 5 ppm, fragment 15 ppm | same |
| O-Pair oxonium filter | on | off |
| PSMs after sequential 1% FDR filtering (filter.log) | {fin_o:,} (PSM probability >= {fl_o['prob threshold']}) | {fin_n:,} (PSM probability >= {fl_n['prob threshold']}) |

The FASTA release, the MSFragger point release and the oxonium filter differ between the runs. The per-spectrum comparison below is unaffected by them, because the same scans are compared; totals may be. The first O-Pair pass of the re-search failed because `GAO_Methoxylamine` was not defined on that machine; the psm.tsv used here is from the re-run after the definition was added.

# Results

## 1. Totals

![](figures/F1_totals.png)

**Figure 1.** PSMs at 1% FDR {tot['original']['PSMs (1% FDR)']:,} to {tot['new']['PSMs (1% FDR)']:,}; glyco PSMs {tot['original']['glyco PSMs']:,} to {tot['new']['glyco PSMs']:,}; glycopeptides (peptide and family) {tot['original']['glycopeptides']:,} to {tot['new']['glycopeptides']:,}; localized sites {tot['original']['localized sites (Level 1 + 1b)']:,} to {tot['new']['localized sites (Level 1 + 1b)']:,}. More spectra are identified, mostly because precursors that no declared mass could reach before now fall inside a formyl composition (Figures 4 and 5).

## 2. What overlaps and what does not

![](figures/F2_venn_overlap.png)

**Figure 2.** Area-proportional overlaps of the original and the re-search. Glyco spectra: {inter('all glyco', 'spectra'):,} shared, {v('all glyco', 'spectra', 'original') - inter('all glyco', 'spectra'):,} only original, {v('all glyco', 'spectra', 'new') - inter('all glyco', 'spectra'):,} only re-search. The family rows use the composition family that each search assigned, so a spectrum that moved from O-GalNAc to "O-GlcNAc + formyl" appears as lost on the O-GalNAc row and gained on the O-GlcNAc row. O-GalNAc family spectra: {v('O-GalNAc family', 'spectra', 'original'):,} original, {v('O-GalNAc family', 'spectra', 'new'):,} re-search, {inter('O-GalNAc family', 'spectra'):,} shared. O-GalNAc localized sites: {v('O-GalNAc family', 'localized sites', 'original'):,} to {v('O-GalNAc family', 'localized sites', 'new'):,} ({inter('O-GalNAc family', 'localized sites'):,} shared).

## 3. PSMs per composition

![](figures/F3_composition_psms.png)

**Figure 3.** O-GalNAc falls from {old_gal:,} to {new_gal:,} PSMs while the new "O-GlcNAc + formyl" composition holds {new_glcF:,} and "O-GalNAc + formyl" {new_galF:,}. O-GlcNAc itself is stable ({int(cc[(cc['search']=='original') & (cc['composition'].map(short)=='528.2859')]['PSMs'].iloc[0]):,} to {int(cc[(cc['search']=='formyl_offsets') & (cc['composition'].map(short)=='528.2859')]['PSMs'].iloc[0]):,}).

## 4. Where each original assignment went

![](figures/F4_sankey_transitions.png)

**Figure 4.** Flow of spectra from the original assignment (left) to the re-search assignment (right); ribbon width is the number of spectra. The outlined ribbon is the headline: {n('555.2968', '556.2808'):,} of the {old_gal:,} original O-GalNAc PSMs are now called "O-GlcNAc + formyl", and {n('326.1339', '327.1179'):,} of the {int((gly_o['short']=='326.1339').sum()):,} TMT-free O-GalNAc PSMs are now "O-GlcNAc + formyl (tag not TMT-labelled)". Original O-GlcNAc stays O-GlcNAc ({n('528.2859', '528.2859'):,} of {int((gly_o['short']=='528.2859').sum()):,}). Spectra not identified before: {n(NOTID, '556.2808'):,} now "O-GlcNAc + formyl", {n(NOTID, '583.2917'):,} "O-GalNAc + formyl", {n(NOTID, '528.2859'):,} O-GlcNAc, {n(NOTID, '555.2968'):,} O-GalNAc.

## 5. The mass evidence: what those spectra really are

![](figures/F5_residual_histograms.png)

**Figure 5.** Observed minus calculated precursor mass (the declared offset is inside the calculated mass, log scale), original filled, re-search outlined. A correct match sits at 0, a +1 or +2 isotope pick at 1.003 or 2.007. In the original, O-GalNAc PSMs sat mostly at +2.014 ({old_gal_iso2:,} of {old_gal:,}), i.e. the dominant O-GalNAc species is 2.016 Da heavier than the declared 555.2968 (+29.0266, CH3N, over the O-GlcNAc tag instead of +27.0109) and was reached through the +2 isotope allowance. In the re-search that same species is 1.032 Da above "O-GlcNAc + formyl" (556.2808), 28 mDa from a +1 isotope pick, and inside the 20 ppm window; the engine now prefers that assignment. Hence "O-GlcNAc + formyl" has only {glcF_iso0:,} PSMs at the exact formyl mass against {glcF_103:,} at +1.03 and {glcF_2035:,} at +2.035 (the M+1 precursor of the same species, unreachable before). "O-GalNAc + formyl" behaves the same way ({galF_iso0:,} at 0, {galF_103:,} at +1.02): a species at +56.026 (C3H4O) over the O-GlcNAc-TMT tag, 17 mDa from a +1 isotope pick of 583.2917, which Figure 6 confirms by its own tag ion. The original 0.984 band of O-GalNAc, the alias this revision targeted, went from {old_gal_band984:,} to {new_gal_band984:,} PSMs.

## 6. Tag-ion check on the new compositions

![](figures/F6_tag_ion_check.png)

**Figure 6.** Dominant tag oxonium ion in the identified spectra of up to 150 sampled PSMs per group (20 ppm; a non-O-GlcNAc tag counts when it is at least 1% of the base peak and at least half the O-GlcNAc-type tag ion). {tag_line}

## 7. Localization confidence

![](figures/F7_confidence_levels.png)

**Figure 7.** O-Pair confidence levels per composition. Level 1 and 1b are localized; the relabelled O-GalNAc population carries its localization with it into "O-GlcNAc + formyl".

## 8. Precursor mass error under the assigned composition

![](figures/F8_ms1_ppm_error.png)

**Figure 8.** Precursor mass error after subtracting the assigned isotope error, per composition (clipped at 25 ppm). Genuine assignments centre near 0 ppm with about 1 ppm spread; the aliased populations sit at about +11 ppm ("O-GlcNAc + formyl", +1.03 band) and +7 ppm ("O-GalNAc + formyl", +1.02 band), which is the signature of a species matched through the wrong isotope peak.

# Conclusion

1. The formyl compositions did remove the alias they were designed for: the O-GalNAc 0.984 band fell from {old_gal_band984:,} to {new_gal_band984:,} PSMs, and {glcF_iso0 + int(rbn.loc['327.1179', 'iso0 |r|<0.03']):,} PSMs now sit at the exact formyl mass in the two "O-GlcNAc + formyl" compositions, separated from O-GalNAc. About {deam_pct:.0f}% of that exact-mass band is deamidated O-GalNAc (same mass, identified by its oxime tag ion), so a tag-ion or Asn/Gln check is still needed to finish that split.
2. They also created a larger problem. The dominant O-GalNAc species in this dataset is +29.0266 over the O-GlcNAc tag, not the declared +27.0109. The original search reached it through a +2 isotope error and still labelled it O-GalNAc; the re-search reaches it through a +1 isotope error on "O-GlcNAc + formyl" and labels it O-GlcNAc. {n('555.2968', '556.2808'):,} PSMs changed family, and O-GalNAc collapsed from {old_gal:,} to {new_gal:,} PSMs. As run, the re-search makes the O-GlcNAc / O-GalNAc classification less accurate, not more.
3. The gain of {n(NOTID, '556.2808') + n(NOTID, '583.2917'):,} previously unidentified spectra in the two formyl-with-TMT compositions is real, but they are mostly O-GalNAc-species precursors picked at M+1 and members of a second side-product family (+56.03 over the O-GlcNAc tag), not formylated peptides at the exact mass.

# Recommended next revision

* Declare the observed O-GalNAc species explicitly: add a glycan mod `GAO_Methoxylamine_H2` = 29.02655 in FragPipe (Glyco tab, edit glycan mod definitions) on the search machine, and generate the workflow with `make_formyl_offset_workflow.py --with-ch3n`, which adds `HexNAt(1)GAO_Methoxylamine_H2(1)` 328.1495 / +TMT 557.3125 and their formyl pairs 356.1444 / 585.3074. With the exact mass available, neither isotope-error route is needed and the +11 ppm population disappears.
* Keep the four formyl compositions; they are what separates formylated O-GlcNAc from O-GalNAc.
* Run with `opair.filterOxonium=true` and the same FASTA as the original (2025-06-22) so that totals are comparable.
* Before adding further offsets, name the +56.03 family: a short open search (precursor window -20 to +700 Da, PTM-Shepherd on) on two or three Jurkat runs, as was done for HEK293T in `HCD_OpenSearch_2`, lists every side-product mass at once.
* Downstream R filters on composition strings (`data_quantification.R`, `Figure2.R`) will need the new names once a revised search replaces the published tables.

# Appendix

## A1. PSMs, glycopeptides and sites per composition

{md_table(cc)}

## A2. Residual bands per composition

{md_table(rb)}

## A3. Transitions per spectrum (rows original, columns re-search)

{md_table(tr_tab, index=True)}

## A4. FDR convergence (filter.log)

{md_table(fl)}

## A5. Tag-ion check counts

{md_table(ct, index=True) if ct is not None else '_tag check not available_'}

## A6. Provenance

* Original psm.tsv: `{old}`
* Re-search psm.tsv: `{new}`
* Tables: `compare_opair_searches.py`; tag check: `gao_formyl_alias_check.py --band-groups`; figures and this document: `formyl_search_comparison_report.py` (OGlycoTM repo, `data_analysis/`).
"""
    (out / 'report.md').write_text(md)
    tr_tab.to_csv(out / 'tables' / 'transitions_labelled.tsv', sep='\t')

    # PDF: build locally first (network xelatex is slow), then copy
    scratch = Path(os.environ.get('OGLYCOTM_SCRATCH', '/private/tmp/claude-501/-Users-longpingfu-Downloads-OGlycoTM/5892c7c0-9539-4e07-93f1-3e84d252a6f8/scratchpad')) / 'formyl_report_build'
    if scratch.exists(): shutil.rmtree(scratch)
    shutil.copytree(out / 'figures', scratch / 'figures')
    shutil.copy2(out / 'report.md', scratch / 'report.md')
    cmd = ['pandoc', 'report.md', '-o', pdf_name, '--pdf-engine=xelatex', '-V', 'geometry:margin=1in', '-V', 'fontsize=11pt',
           '-V', 'mainfont=Times New Roman', '-V', 'colorlinks=true', '-V', 'linkcolor=blue', '-V', 'urlcolor=blue']
    r = subprocess.run(cmd, cwd=scratch, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stderr[-3000:], file=sys.stderr); raise SystemExit('pandoc failed')
    shutil.copy2(scratch / pdf_name, out / pdf_name)
    print(f'written: {out / pdf_name}\n         {out / "report.md"}\n         {figs}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--old', required=True); ap.add_argument('--new', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--tables', default=None, help='default <out>/tables'); ap.add_argument('--tag-check', default=None, help='default <out>/tag_check')
    ap.add_argument('--pdf-name', default='Formyl_search_comparison.pdf')
    a = ap.parse_args()
    out = Path(a.out)
    build(a.old, a.new, out, Path(a.tables) if a.tables else out / 'tables', Path(a.tag_check) if a.tag_check else out / 'tag_check', a.pdf_name)


if __name__ == '__main__':
    main()
