#!/usr/bin/env python3
"""Compare two O-Pair searches of the same runs (old vs new psm.tsv).

Built for the GAO-formyl revision of the Jurkat EThcD O-Pair TMT search, but
generic: any two FragPipe/O-Pair psm.tsv files over the same spectra.

Outputs (in --out):
  composition_counts.tsv   PSMs / glycopeptides / sites / confidence levels per composition, per search
  residual_bands.tsv       observed-minus-calculated residual bands per composition, per search
                           (iso0, the 0.984 band split by N/Q, 13C, iso2, other)
  transitions.tsv          old composition -> new composition per spectrum (file.scan.scan.charge)
  filter_log.tsv           FDR convergence lines from each search's filter.log, when present
  report.md                the tables above with a short reading

Reuses opair_utils.load_opair_glyco (decoys/contaminants dropped, numeric O-Pair score).

Usage
  python3 data_analysis/compare_opair_searches.py --old OLD/OGlyco/psm.tsv --new NEW/OGlyco/psm.tsv --out NEW/comparison
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.expanduser('~/Downloads/OGlyco_DBA/data_analysis'))
from opair_utils import load_opair_glyco  # noqa: E402

COMP = 'Total Glycan Composition'
NONE = '(no glycan)'
SITE_RE = re.compile(r'([STYC])(\d+)')


def load(path: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    full = pd.read_csv(path, sep='\t', low_memory=False)
    full[COMP] = full[COMP].fillna('').replace('', NONE)
    glyco = load_opair_glyco(path)
    glyco[COMP] = glyco[COMP].fillna('').replace('', NONE)
    glyco['res'] = glyco['Calibrated Observed Mass'].astype(float) - glyco['Calculated Peptide Mass'].astype(float)
    glyco['has_NQ'] = glyco['Peptide'].str.contains('[NQ]', regex=True)
    glyco['ppm0'] = glyco['res'] / glyco['Calibrated Observed Mass'].astype(float) * 1e6
    return full, glyco


def site_keys(df: pd.DataFrame) -> pd.Series:
    """Protein-level glycosite key from Best Positions + Protein Start (first site only)."""
    def one(r):
        m = SITE_RE.search(str(r['Best Positions']))
        if not m:
            return None
        try:
            return f"{r['Protein ID']}_{m.group(1)}{int(r['Protein Start']) + int(m.group(2)) - 1}"
        except (TypeError, ValueError):
            return None
    return df.apply(one, axis=1)


def composition_counts(glyco: pd.DataFrame, label: str) -> pd.DataFrame:
    g = glyco.copy()
    g['gp'] = g['Peptide'] + '|' + g[COMP]
    g['site'] = site_keys(g)
    loc = g[g['Confidence Level'].isin(['Level1', 'Level1b'])]
    rows = []
    for comp, d in g.groupby(COMP):
        dl = loc[loc[COMP] == comp]
        rows.append({'search': label, 'composition': comp, 'PSMs': len(d),
                     'glycopeptides': d['gp'].nunique(),
                     'sites_Level1_1b': dl['site'].dropna().nunique(),
                     'Level1': int((d['Confidence Level'] == 'Level1').sum()),
                     'Level1b': int((d['Confidence Level'] == 'Level1b').sum()),
                     'Level3': int((d['Confidence Level'] == 'Level3').sum()),
                     'median_ppm_iso0': round(float(d.loc[d['res'].abs() < 0.03, 'ppm0'].median()), 2)})
    rows.append({'search': label, 'composition': 'ALL glyco', 'PSMs': len(g), 'glycopeptides': g['gp'].nunique(),
                 'sites_Level1_1b': loc['site'].dropna().nunique(),
                 'Level1': int((g['Confidence Level'] == 'Level1').sum()),
                 'Level1b': int((g['Confidence Level'] == 'Level1b').sum()),
                 'Level3': int((g['Confidence Level'] == 'Level3').sum()), 'median_ppm_iso0': np.nan})
    return pd.DataFrame(rows)


def residual_bands(glyco: pd.DataFrame, label: str) -> pd.DataFrame:
    rows = []
    for comp, d in glyco.groupby(COMP):
        r = d['res']
        band = r.between(0.970, 0.993)
        rows.append({'search': label, 'composition': comp, 'n': len(d),
                     'iso0 |r|<0.03': int((r.abs() < 0.03).sum()),
                     'band984 (0.970-0.993)': int(band.sum()),
                     'band984 with N/Q': int((band & d['has_NQ']).sum()),
                     'band984 no N/Q': int((band & ~d['has_NQ']).sum()),
                     'band984 no N/Q %': round(100 * float((band & ~d['has_NQ']).sum()) / max(1, int(band.sum())), 1),
                     '13C (0.995-1.015)': int(r.between(0.995, 1.015).sum()),
                     'CH3N as iso1 (1.018-1.050)': int(r.between(1.018, 1.050).sum()),
                     '13C2 (1.995-2.012)': int(r.between(1.995, 2.012).sum()),
                     '+2.016 (2.012-2.025)': int(r.between(2.012, 2.025).sum()),
                     'CH3N M+1 as iso2 (2.025-2.050)': int(r.between(2.025, 2.050).sum()),
                     'median res (Da)': round(float(r.median()), 4)})
    return pd.DataFrame(rows)


def transitions(full_old: pd.DataFrame, full_new: pd.DataFrame, labels: tuple[str, str]) -> pd.DataFrame:
    a = full_old[['Spectrum', COMP]].rename(columns={COMP: labels[0]})
    b = full_new[['Spectrum', COMP]].rename(columns={COMP: labels[1]})
    m = a.merge(b, on='Spectrum', how='outer')
    m[labels[0]] = m[labels[0]].fillna('not identified')
    m[labels[1]] = m[labels[1]].fillna('not identified')
    return pd.crosstab(m[labels[0]], m[labels[1]], margins=True, margins_name='total')


def filter_log(psm_path: str, label: str) -> pd.DataFrame:
    p = Path(psm_path).parent / 'filter.log'
    rows = []
    if p.exists():
        for ln in p.read_text(errors='replace').splitlines():
            m = re.search(r'Converged to ([\d.]+) % FDR with (\d+) (\w+)".*?threshold=([\d.]+)', ln)
            if m:
                rows.append({'search': label, 'level': m.group(3), 'FDR %': m.group(1),
                             'count': int(m.group(2)), 'prob threshold': float(m.group(4))})
            m2 = re.search(r'Final report numbers.*?ions=(\d+) peptides=(\d+) proteins=(\d+) psms=(\d+)', ln)
            if m2:
                rows.append({'search': label, 'level': 'final report', 'FDR %': '',
                             'count': int(m2.group(4)), 'prob threshold': np.nan})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--old', required=True)
    ap.add_argument('--new', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--labels', default='old,new')
    a = ap.parse_args()
    lab = tuple(a.labels.split(','))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    full_o, gly_o = load(a.old)
    full_n, gly_n = load(a.new)
    cc = pd.concat([composition_counts(gly_o, lab[0]), composition_counts(gly_n, lab[1])], ignore_index=True)
    rb = pd.concat([residual_bands(gly_o, lab[0]), residual_bands(gly_n, lab[1])], ignore_index=True)
    tr = transitions(full_o, full_n, lab)
    fl = pd.concat([filter_log(a.old, lab[0]), filter_log(a.new, lab[1])], ignore_index=True)

    cc.to_csv(out / 'composition_counts.tsv', sep='\t', index=False)
    rb.to_csv(out / 'residual_bands.tsv', sep='\t', index=False)
    tr.to_csv(out / 'transitions.tsv', sep='\t')
    fl.to_csv(out / 'filter_log.tsv', sep='\t', index=False)

    new_only = full_n[~full_n['Spectrum'].isin(full_o['Spectrum'])]
    old_only = full_o[~full_o['Spectrum'].isin(full_n['Spectrum'])]
    gains = new_only[COMP].value_counts().rename('spectra only in ' + lab[1]).to_frame()
    losses = old_only[COMP].value_counts().rename('spectra only in ' + lab[0]).to_frame()

    md = [f'# O-Pair search comparison: {lab[0]} vs {lab[1]}', '',
          f'* {lab[0]}: `{a.old}`  ({len(full_o)} PSMs, {len(gly_o)} glyco PSMs)',
          f'* {lab[1]}: `{a.new}`  ({len(full_n)} PSMs, {len(gly_n)} glyco PSMs)', '',
          'Residual = Calibrated Observed Mass - Calculated Peptide Mass (the declared offset is inside the '
          'calculated mass, so a true match sits at 0, a +1 isotope pick at 1.0034, the formyl / deamidation '
          'alias at 0.984, the +29.0266 (CH3N) O-GalNAc species at 1.032 when matched as a formyl composition '
          'with a +1 isotope error, and its M+1 precursor at 2.035). In a search that declares the formyl '
          'compositions, the 0.984 band of the O-GalNAc groups should fall to the deamidation background seen '
          'in the O-GlcNAc groups (about 5 % N/Q-free).', '',
          '## Per-composition counts', '', cc.to_markdown(index=False), '',
          '## Residual bands', '', rb.to_markdown(index=False), '',
          f'## Transitions per spectrum ({lab[0]} rows -> {lab[1]} columns)', '', tr.to_markdown(), '',
          f'## Spectra identified only in {lab[1]}', '', gains.to_markdown(), '',
          f'## Spectra identified only in {lab[0]}', '', losses.to_markdown(), '',
          '## FDR convergence (filter.log)', '', (fl.to_markdown(index=False) if len(fl) else '_no filter.log found_'), '']
    (out / 'report.md').write_text('\n'.join(md))
    print('\n'.join(md))
    print(f'\nwritten to {out}')


if __name__ == '__main__':
    main()
