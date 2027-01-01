#!/usr/bin/env python3
"""Spectrum-level check of the GAO formyl alias in the Jurkat O-glyco search.

Question
--------
GAO adds a +27.994915 (CO, UniMod Formyl) side product onto the GAO-derived
moiety (N-terminal profiling project, ~23 % of probe-bearing PSMs).  In the
OGlycoTM joint O-GlcNAc / O-GalNAc search that species was never declared.
An O-GlcNAc peptide carrying it has tag mass 528.285902 + 27.994915 =
556.280817, which is 19.3 mDa (7.7 ppm at 2500 Da) from O-GalNAc
555.296801 + one 13C = 556.300156.  With isotope error 0/1/2 at 20 ppm the
engine therefore files formylated O-GlcNAc peptides as O-GalNAc with a +1
isotope error.  The same holds for the no-TMT pair (327.117885 vs 327.137224).

This script takes the O-GalNAc PSMs whose observed-minus-calculated residual
sits in the 0.984 Da band and asks the spectra which species they are.

Evidence per PSM (all read-only)
  mass      ppm error under "formyl monoisotopic" vs "+1 isotope of declared"
  oxonium   tag oxonium ions in the identified MS2:
            formyl-O-GlcNAc tag 557.2881 (no-TMT 328.1252) vs
            O-GalNAc tag 556.3041 (no-TMT 327.1412)
  MS1       a peak one 13C below the selected precursor means a true isotope
            pick; its absence means the selected peak was monoisotopic
  sequence  N or Q present (deamidation, also +0.984, is possible) or not

Reused code: opair_utils.load_opair_glyco / find_preceding_ms1,
mzml_utils.open_spectra / search_ions / parse_spectrum_id / find_mzml_file / PROTON.

Usage
  python3 data_analysis/gao_formyl_alias_check.py            # Jurkat defaults
  python3 data_analysis/gao_formyl_alias_check.py --limit 40  # quick smoke test
"""
from __future__ import annotations

import argparse
import collections
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.expanduser('~/Downloads/OGlyco_DBA/data_analysis'))
from opair_utils import load_opair_glyco, find_preceding_ms1  # noqa: E402
from mzml_utils import (open_spectra, search_ions, parse_spectrum_id,  # noqa: E402
                        find_mzml_file, PROTON)

# --- masses (monoisotopic), all derived, none typed as sums -----------------
HEXNAT = 299.12297          # click tag remnant on HexNAz, as declared in the workflow
TMT = 229.162932            # TMT6plex
GAO_MEO = 27.010899         # CHN: GAO oxidation (-2H) + methoxylamine oxime
FORMYL = 27.994915          # CO, UniMod Formyl
CH3N = 29.026549            # observed O-GalNAc species (side observation)
C13 = 1.003355
DEAM = 0.984016             # deamidation, the other +0.984
C3H4O = 56.026215           # 584.3121 - 528.2859: the unknown side-product family in the 583.29 group

NET = '/Volumes/cos-lab-rwu60/Longping/OGlycoTM_Final_Version/OGlycoTM_Jurkat'
DEFAULT_PSM = f'{NET}/OGlyco/EThcD_OPair_TMT_Search/OGlyco/psm.tsv'
DEFAULT_MZML_DIR = NET
DEFAULT_OUT = f'{NET}/OGlyco/EThcD_OPair_TMT_Formyl_Search/alias_check'

COMP = {
    'OG_TMT': 'HexNAt(1)TMT6plex(1) % 528.2859',
    'OGAL_TMT': 'HexNAt(1)GAO_Methoxylamine(1)TMT6plex(1) % 555.2968',
    'OG': 'HexNAt(1) % 299.1230',
    'OGAL': 'HexNAt(1)GAO_Methoxylamine(1) % 326.1339',
}
TAG = {
    'OG': HEXNAT,
    'OG_TMT': HEXNAT + TMT,
    'OGAL': HEXNAT + GAO_MEO,
    'OGAL_TMT': HEXNAT + GAO_MEO + TMT,
    'OG_F': HEXNAT + FORMYL,
    'OG_TMT_F': HEXNAT + TMT + FORMYL,
    'OGAL_CH3N': HEXNAT + CH3N,
    'OGAL_TMT_CH3N': HEXNAT + CH3N + TMT,
    'OGAL_F': HEXNAT + GAO_MEO + FORMYL,               # declared O-GalNAc (oxime) + formyl, no TMT  354.1288
    'OGAL_TMT_F': HEXNAT + GAO_MEO + FORMYL + TMT,     # same with TMT                              583.2917
    'OGAL_CH3N_F': HEXNAT + CH3N + FORMYL,             # CH3N O-GalNAc species + formyl, no TMT      356.1444
    'OGAL_TMT_CH3N_F': HEXNAT + CH3N + FORMYL + TMT,   # same with TMT                              585.3074
    'OG_TMT_C3H4O': HEXNAT + TMT + C3H4O,              # the +56.026 family seen at 584.31 (unknown)  584.3121
}
OXONIUM = {f'oxo_{k}': v + PROTON for k, v in TAG.items()}
OXONIUM['oxo_HexNAc_204'] = 204.086649
OXONIUM['oxo_HexNAc_138'] = 138.055035

BAND_LO, BAND_HI = 0.970, 0.993      # the "0.984 band"
OXO_MIN_REL = 1.0                    # % of base peak to call a tag oxonium present
OXO_GAL_VS_GLC = 0.5                 # O-GalNAc tag ion must be >= this fraction of the O-GlcNAc-type tag ion
MS2_PPM = 20.0
MS1_PPM = 10.0


def residual(df: pd.DataFrame) -> pd.Series:
    return df['Calibrated Observed Mass'].astype(float) - df['Calculated Peptide Mass'].astype(float)


def select_sets(glyco: pd.DataFrame, n_ctrl: int, seed: int) -> pd.DataFrame:
    """Candidates (O-GalNAc in the 0.984 band) plus control sets, labelled in column `set`."""
    g = glyco.copy()
    g['res'] = residual(g)
    comp = g['Total Glycan Composition']
    band = g['res'].between(BAND_LO, BAND_HI)
    iso0 = g['res'].abs() < 0.010
    c13 = g['res'].between(0.998, 1.010)
    parts = []

    def take(mask, name, sample=None):
        d = g[mask].copy()
        if sample is not None and len(d) > sample:
            d = d.sample(sample, random_state=seed)
        d['set'] = name
        parts.append(d)

    take((comp == COMP['OGAL_TMT']) & band, 'cand_OGalNAc_TMT_band984')
    take((comp == COMP['OGAL']) & band, 'cand_OGalNAc_noTMT_band984')
    take((comp == COMP['OGAL_TMT']) & iso0, 'ctrl_OGalNAc_TMT_iso0', n_ctrl)
    take((comp == COMP['OGAL_TMT']) & c13, 'ctrl_OGalNAc_TMT_13C', n_ctrl)
    take((comp == COMP['OG_TMT']) & band, 'ctrl_OGlcNAc_TMT_band984_deamidation', n_ctrl)
    take((comp == COMP['OG_TMT']) & iso0, 'ctrl_OGlcNAc_TMT_iso0', n_ctrl)
    out = pd.concat(parts, ignore_index=True)
    out['has_NQ'] = out['Peptide'].str.contains('[NQ]', regex=True)
    out['tmt_on_tag'] = out['Total Glycan Composition'].str.contains('TMT6plex')
    return out


BAND_GROUPS = [   # (short composition mass, residual lo, residual hi, set name)
    ('556.2808', -0.03, 0.03,  '556.2808 res 0 (exact formyl mass)'),
    ('556.2808', 1.018, 1.050, '556.2808 res +1.03 (CH3N species as iso1?)'),
    ('556.2808', 2.012, 2.025, '556.2808 res +2.016'),
    ('556.2808', 2.025, 2.050, '556.2808 res +2.035 (CH3N M+1 as iso2?)'),
    ('583.2917', -0.03, 0.03,  '583.2917 res 0'),
    ('583.2917', 1.010, 1.035, '583.2917 res +1.02'),
    ('583.2917', 2.010, 2.040, '583.2917 res +2.02'),
    ('327.1179', -0.03, 0.03,  '327.1179 res 0'),
    ('327.1179', 1.018, 1.050, '327.1179 res +1.03'),
    ('354.1288', -9, 9,        '354.1288 all'),
    ('528.2859', -0.03, 0.03,  'ctrl 528.2859 res 0 (O-GlcNAc)'),
    ('555.2968', -0.03, 0.03,  'ctrl 555.2968 res 0 (O-GalNAc oxime)'),
    ('555.2968', 1.95, 2.05,   'ctrl 555.2968 res +2.01'),
]


def select_band_groups(glyco: pd.DataFrame, n_ctrl: int, seed: int) -> pd.DataFrame:
    g = glyco.copy()
    g['res'] = residual(g)
    g['short'] = g['Total Glycan Composition'].str.split(' % ').str[-1]
    parts = []
    for short, lo, hi, name in BAND_GROUPS:
        d = g[(g['short'] == short) & g['res'].between(lo, hi)].copy()
        if len(d) > n_ctrl:
            d = d.sample(n_ctrl, random_state=seed)
        d['set'] = name
        parts.append(d)
    out = pd.concat(parts, ignore_index=True)
    out['has_NQ'] = out['Peptide'].str.contains('[NQ]', regex=True)
    out['tmt_on_tag'] = out['Total Glycan Composition'].str.contains('TMT6plex')
    return out


def hypotheses_ppm(row) -> dict:
    """ppm error of the observed residual under each explanation."""
    obs = float(row['Calibrated Observed Mass'])
    r = float(row['res'])
    return {
        'ppm_if_13C_pick': (r - C13) / obs * 1e6,
        'ppm_if_formyl_mono': (r - (FORMYL - GAO_MEO)) / obs * 1e6,   # 0.984016 + declared offset
        'ppm_if_deamidation': (r - DEAM) / obs * 1e6,
    }


def ms2_evidence(spec, tmt: bool) -> dict:
    hits = search_ions(spec.mz, spec.intensity, OXONIUM, tolerance=MS2_PPM, unit='ppm')
    out = {'activation': spec.activation_type, 'n_peaks': spec.n_peaks}
    for k, h in hits.items():
        out[f'{k}_rel'] = round(h['rel_intensity'], 3) if h else 0.0
        out[f'{k}_ppm'] = round(h['ppm_error'], 2) if h else np.nan
    out['oxonium_call'] = oxonium_call(out, tmt)
    return out


def oxonium_call(rel: dict, tmt: bool) -> str:
    """Tag call from relative oxonium intensities (% base peak).

    The O-GalNAc tag ion must be >= OXO_MIN_REL and at least OXO_GAL_VS_GLC of the
    O-GlcNAc-type tag ion (529.29 / 300.13), because the O-GalNAc tag also yields the
    529.29 fragment (loss of the methoxylamine part) and O-GlcNAc spectra carry a small
    peak at 556.30 in 20-30 % of cases at a bare 0.5 % threshold.  With this rule the
    O-GlcNAc controls pass at 0-1 % and the O-GalNAc controls at 73 % (residual 0) and
    43 % (13C picks).
    """
    f = rel['oxo_OG_TMT_F_rel' if tmt else 'oxo_OG_F_rel']
    g = rel['oxo_OGAL_TMT_rel' if tmt else 'oxo_OGAL_rel']
    glc = rel['oxo_OG_TMT_rel' if tmt else 'oxo_OG_rel']
    # the "no-TMT" compositions in practice carry the TMT tag ion too, so take the larger
    glc = max(glc, rel['oxo_OG_TMT_rel'])
    f_ok = f >= OXO_MIN_REL
    g_ok = g >= OXO_MIN_REL and g >= OXO_GAL_VS_GLC * glc
    return 'both' if f_ok and g_ok else 'formyl_OGlcNAc_tag' if f_ok else 'OGalNAc_tag' if g_ok else 'neither'


def preceding_ms1_scans(reader, scan: int, n: int = 5):
    """Up to n MS1 scans before `scan`, nearest first. The precursor list of an
    HCD-pd-EThcD cycle is often built from an MS1 several survey scans back."""
    out, s = [], scan
    while len(out) < n:
        ms1 = find_preceding_ms1(reader, s)
        if ms1 is None:
            break
        out.append(ms1)
        s = ms1.scan_num
    return out


def ms1_evidence(reader, scan: int, sel_mz: float, z: int) -> dict:
    out = {'ms1_scan': np.nan, 'ms1_M0_ppm': np.nan, 'ms1_Mminus1_rel_to_M0': np.nan, 'ms1_call': 'no_ms1'}
    scans = preceding_ms1_scans(reader, scan)
    if not scans:
        return out
    targets = {'Mm1': sel_mz - C13 / z, 'M0': sel_mz, 'Mp1': sel_mz + C13 / z}
    chosen = None
    for tol in (MS1_PPM, 3 * MS1_PPM):          # nearest MS1 holding the selected peak, tight then loose
        for ms1 in scans:
            hits = search_ions(ms1.mz, ms1.intensity, targets, tolerance=tol, unit='ppm')
            if hits['M0']:
                chosen = (ms1, hits, tol)
                break
        if chosen:
            break
    if chosen is None:
        out['ms1_call'] = 'M0_not_found'
        out['ms1_scan'] = scans[0].scan_num
        return out
    ms1, hits, tol = chosen
    m0 = hits['M0']['intensity']
    mm1 = hits['Mm1']['intensity'] if hits['Mm1'] else 0.0
    mp1 = hits['Mp1']['intensity'] if hits['Mp1'] else 0.0
    ratio = mm1 / m0
    out.update({'ms1_scan': ms1.scan_num, 'ms1_M0_ppm': round(hits['M0']['ppm_error'], 2),
                'ms1_M0_int': m0, 'ms1_Mminus1_int': mm1, 'ms1_Mplus1_int': mp1,
                'ms1_Mminus1_rel_to_M0': round(ratio, 3),
                'ms1_call': 'isotope_pick' if ratio >= 0.30 else 'monoisotopic' if ratio < 0.10 else 'unclear'})
    return out


TAG_FAMILIES = {   # label: (TMT-tag key, no-TMT key)
    'O-GalNAc oxime tag (556.30/327.14)': ('oxo_OGAL_TMT_rel', 'oxo_OGAL_rel'),
    'O-GalNAc CH3N tag (558.32/329.16)': ('oxo_OGAL_TMT_CH3N_rel', 'oxo_OGAL_CH3N_rel'),
    'formyl-on-sugar tag (557.29/328.13)': ('oxo_OG_TMT_F_rel', 'oxo_OG_F_rel'),
    'O-GalNAc oxime+formyl tag (584.30/355.14)': ('oxo_OGAL_TMT_F_rel', 'oxo_OGAL_F_rel'),
    'O-GalNAc CH3N+formyl tag (586.31/357.15)': ('oxo_OGAL_TMT_CH3N_F_rel', 'oxo_OGAL_CH3N_F_rel'),
    '+56.03 tag (585.32)': ('oxo_OG_TMT_C3H4O_rel', 'oxo_OG_TMT_C3H4O_rel'),
}


def tag_pattern(rel: dict) -> str:
    """Dominant tag among the candidate tag oxonium ions (both TMT states considered).
    A non-O-GlcNAc tag wins when it is >= OXO_MIN_REL and >= OXO_GAL_VS_GLC x the O-GlcNAc-type
    tag ion; otherwise 'O-GlcNAc tag only' if that ion is >= 2 %, else 'no tag ions'."""
    glc = max(rel.get('oxo_OG_TMT_rel', 0.0) or 0.0, rel.get('oxo_OG_rel', 0.0) or 0.0)
    best, best_rel = None, 0.0
    for label, (k_tmt, k_no) in TAG_FAMILIES.items():
        v = max(rel.get(k_tmt, 0.0) or 0.0, rel.get(k_no, 0.0) or 0.0)
        if v >= OXO_MIN_REL and v >= OXO_GAL_VS_GLC * glc and v > best_rel:
            best, best_rel = label, v
    if best:
        return best
    return 'O-GlcNAc tag only (529.29/300.13)' if glc >= 2.0 else 'no tag ions'


def verdict(row) -> str:
    oc = row['oxonium_call']
    if oc == 'formyl_OGlcNAc_tag':
        return 'formyl_on_sugar_tag'
    if oc == 'OGalNAc_tag':
        return 'OGalNAc_tag_deamidated' if row['has_NQ'] else 'OGalNAc_tag_unexplained_+0.984'
    if oc == 'both':
        return 'both_tags_chimeric'
    glc = max(row.get('oxo_OG_TMT_rel', 0.0) or 0.0, row.get('oxo_OG_rel', 0.0) or 0.0)
    return 'OGlcNAc_type_tag_only' if glc >= 2.0 else 'no_tag_ions'


def run(psm: str, mzml_dir: str, out_dir: str, n_ctrl: int, seed: int, limit: int | None,
        band_groups: bool = False) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    glyco = load_opair_glyco(psm)
    sel = select_band_groups(glyco, n_ctrl, seed) if band_groups else select_sets(glyco, n_ctrl, seed)
    if limit:
        sel = sel.groupby('set', group_keys=False).apply(lambda d: d.head(limit))
    parsed = sel['Spectrum'].map(parse_spectrum_id)
    sel['file'] = [p[0] for p in parsed]
    sel['scan'] = [int(p[1]) for p in parsed]
    print(f'{len(sel)} PSMs selected:\n{sel["set"].value_counts().to_string()}', flush=True)

    records = []
    t0 = time.time()
    for fname, grp in sel.groupby('file'):
        path = find_mzml_file(fname, mzml_dir)
        if path is None:
            print(f'  ! no mzML for {fname}', file=sys.stderr)
            continue
        with open_spectra(path) as reader:
            for _, r in grp.iterrows():
                rec = r.to_dict()
                rec.update(hypotheses_ppm(r))
                spec = reader.get_spectrum(int(r['scan']))
                if spec is None:
                    rec['oxonium_call'] = 'scan_missing'
                else:
                    rec.update(ms2_evidence(spec, bool(r['tmt_on_tag'])))
                    rec.update(ms1_evidence(reader, int(r['scan']),
                                            float(r['Calibrated Observed M/Z']), int(r['Charge'])))
                rec['verdict'] = verdict(rec)
                rec['tag_pattern'] = tag_pattern(rec)
                records.append(rec)
        print(f'  {fname}: {len(grp)} PSMs done, {time.time()-t0:.0f}s elapsed', flush=True)

    res = pd.DataFrame(records)
    keep = ['set', 'verdict', 'tag_pattern', 'oxonium_call', 'ms1_call', 'has_NQ', 'Spectrum', 'Peptide',
            'Modified Peptide', 'Total Glycan Composition', 'Confidence Level', 'Charge',
            'Calibrated Observed Mass', 'res', 'ppm_if_13C_pick', 'ppm_if_formyl_mono',
            'ppm_if_deamidation', 'activation'] + \
           [c for c in res.columns if c.startswith('oxo_') and c.endswith('_rel')] + \
           ['Calibrated Observed M/Z', 'ms1_scan', 'ms1_M0_ppm', 'ms1_Mminus1_rel_to_M0', 'Protein ID', 'Gene']
    keep = [c for c in keep if c in res.columns]
    res[keep].to_csv(out / 'alias_check_psms.tsv', sep='\t', index=False)
    write_summary(res, out / 'alias_check_summary.md', psm)
    return out


def rescore(out_dir: str, psm: str) -> Path:
    """Recompute oxonium calls and verdicts from the saved per-PSM table."""
    out = Path(out_dir)
    res = pd.read_csv(out / 'alias_check_psms.tsv', sep='\t')
    res['tmt_on_tag'] = res['Total Glycan Composition'].str.contains('TMT6plex')
    res['oxonium_call'] = [oxonium_call(r, bool(r['tmt_on_tag'])) for _, r in res.iterrows()]
    res['verdict'] = [verdict(r) for _, r in res.iterrows()]
    res['tag_pattern'] = [tag_pattern(r) for _, r in res.iterrows()]
    res.to_csv(out / 'alias_check_psms.tsv', sep='\t', index=False)
    write_summary(res, out / 'alias_check_summary.md', psm)
    return out


def write_summary(res: pd.DataFrame, path: Path, psm: str) -> None:
    lines = ['# GAO formyl alias check (spectrum level)', '',
             f'Source PSM table: `{psm}`', '',
             'Sets: `cand_*` are O-GalNAc PSMs matched with a 0.970-0.993 Da residual '
             '(nominal +1 isotope error). Controls: O-GalNAc at residual 0 and at a true 13C '
             '(0.998-1.010), O-GlcNAc in the same 0.984 band (deamidation) and at residual 0.', '',
             f'Tag oxonium m/z searched at {MS2_PPM:g} ppm, called present at >= {OXO_MIN_REL:g} % of base peak '
             f'(O-GalNAc tag additionally >= {OXO_GAL_VS_GLC:g} x the O-GlcNAc-type tag ion): '
             + ', '.join(f'{k} {v:.4f}' for k, v in OXONIUM.items() if k.startswith('oxo_O')), '']
    def block(title, tab):
        lines.extend([f'## {title}', '', tab.to_markdown(), ''])
    if 'tag_pattern' in res.columns:
        block('Dominant tag oxonium pattern by set', pd.crosstab(res['set'], res['tag_pattern']))
    block('Verdict by set', pd.crosstab(res['set'], res['verdict']))
    block('Tag oxonium call by set', pd.crosstab(res['set'], res['oxonium_call']))
    block('Tag oxonium call by set and activation', pd.crosstab([res['set'], res['activation']], res['oxonium_call']))
    block('MS1 call by set (isotope_pick = peak one 13C below the selected precursor)', pd.crosstab(res['set'], res['ms1_call']))
    block('N/Q present by set and verdict', pd.crosstab([res['set'], res['verdict']], res['has_NQ']))
    rate = res.groupby('set')['oxonium_call'].apply(lambda c: (c == 'OGalNAc_tag').mean())
    try:
        p_glc = rate['ctrl_OGlcNAc_TMT_iso0']
        est = []
        for cand in [k for k in rate.index if k.startswith('cand_')]:
            for ctrl in ('ctrl_OGalNAc_TMT_iso0', 'ctrl_OGalNAc_TMT_13C'):
                x = (rate[cand] - p_glc) / (rate[ctrl] - p_glc)
                est.append({'candidate set': cand, 'O-GalNAc reference': ctrl,
                            'O-GalNAc-tag call rate: candidates': round(100 * rate[cand], 1),
                            'reference': round(100 * rate[ctrl], 1), 'O-GlcNAc control': round(100 * p_glc, 1),
                            'estimated O-GalNAc fraction among candidates %': round(100 * max(0.0, min(1.0, x)), 1)})
        block('Set-level mixture estimate (how much of each candidate set is really O-GalNAc)', pd.DataFrame(est))
    except KeyError:
        pass
    med = res.groupby('set')[['ppm_if_13C_pick', 'ppm_if_formyl_mono', 'ppm_if_deamidation']].median().round(2)
    block('Median precursor ppm error under each hypothesis, by set', med)
    oxo_cols = [c for c in res.columns if c.startswith('oxo_O') and c.endswith('_rel')]
    block('Median tag-oxonium relative intensity (% base peak) by set', res.groupby('set')[oxo_cols].median().round(2))
    path.write_text('\n'.join(lines))
    print('\n'.join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--psm', default=DEFAULT_PSM)
    ap.add_argument('--mzml-dir', default=DEFAULT_MZML_DIR)
    ap.add_argument('--out', default=DEFAULT_OUT)
    ap.add_argument('--n-control', type=int, default=150)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--limit', type=int, default=None, help='max PSMs per set (smoke test)')
    ap.add_argument('--band-groups', action='store_true',
                    help='sample groups by composition x residual band (BAND_GROUPS) instead of the 0.984-band candidate design')
    ap.add_argument('--from-tsv', action='store_true',
                    help='re-score verdicts from an existing alias_check_psms.tsv in --out (no spectra read)')
    a = ap.parse_args()
    if a.from_tsv:
        out = rescore(a.out, a.psm)
    else:
        out = run(a.psm, a.mzml_dir, a.out, a.n_control, a.seed, a.limit, a.band_groups)
    print(f'\nwritten: {out / "alias_check_psms.tsv"}\n         {out / "alias_check_summary.md"}')


if __name__ == '__main__':
    main()
