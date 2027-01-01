#!/usr/bin/env python3
"""Subcellular annotation of O-GlcNAc vs O-GalNAc glycoproteins in the original and the formyl-offset Jurkat searches.

Groups are built from composition AND precursor-mass residual, because the formyl-offset search files the
dominant O-GalNAc species (+29.03 over the O-GlcNAc tag) under "O-GlcNAc + formyl" with a +1 isotope error.
Bona-fide filter as in data_filtering.R: localized (Level1/1b) PSMs without a Cys-localized glycan, plus
non-localized PSMs whose peptide has no Cys.

Annotation sources
  UniProt (batched REST search via mzml_utils.structure.uniprot.search): signal peptide, transmembrane,
  extracellular/lumenal topological domain -> `secretory` (same rule as OGalNAc_secretory_downregulated_analysis.R);
  subcellular-location comment -> `uniprot_nucleus`, `uniprot_secreted`.
  HPA (data_source/reference/subcellular_location.tsv, by gene): main location -> nuclear / secretory-pathway / cytosol.

Usage
  python3 data_analysis/formyl_search_localization_check.py --out <search>/comparison/localization
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, os.path.expanduser('~/Downloads/OGlyco_DBA/data_analysis'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_opair_searches import load, COMP  # noqa: E402
import mzml_utils.structure.uniprot as up  # noqa: E402

NET = '/Volumes/cos-lab-rwu60/Longping/OGlycoTM_Final_Version'
OLD = f'{NET}/OGlycoTM_Jurkat/OGlyco/EThcD_OPair_TMT_Search/OGlyco/psm.tsv'
NEW = f'{NET}/OGlycoTM_Jurkat/OGlyco/EThcD_OPair_Formyl_Search_2/OGlycoTM_Jurkat/psm.tsv'
HPA = f'{NET}/data_source/reference/subcellular_location.tsv'
DEFAULT_OUT = f'{NET}/OGlycoTM_Jurkat/OGlyco/EThcD_OPair_Formyl_Search_2/comparison/localization'

GLC = {'299.1230', '528.2859'}; GLC_F = {'327.1179', '556.2808'}
GAL = {'326.1339', '555.2968'}; GAL_F = {'354.1288', '583.2917'}
CYS_GLYCAN = re.compile(r'C\((299|326|327|354|528|555|556|583)\.')
HPA_NUCLEAR = {'Nucleoplasm', 'Nucleoli', 'Nuclear speckles', 'Nuclear bodies', 'Nuclear membrane', 'Nucleoli fibrillar center',
               'Nucleoli rim', 'Kinetochore', 'Mitotic chromosome'}
HPA_SECRETORY = {'Plasma membrane', 'Golgi apparatus', 'Endoplasmic reticulum', 'Vesicles', 'Cell Junctions'}


def bonafide(g: pd.DataFrame) -> pd.DataFrame:
    loc = g['Confidence Level'].isin(['Level1', 'Level1b'])
    keep_loc = loc & ~g['Assigned Modifications'].fillna('').str.contains(CYS_GLYCAN)
    keep_nonloc = ~loc & ~g['Peptide'].str.contains('C')
    return g[keep_loc | keep_nonloc].copy()


def groups(gly: pd.DataFrame, label: str) -> dict[str, set]:
    s = gly[COMP].str.split(' % ').str[-1]; r = gly['res']
    exact = r.abs() < 0.03; ch3n_old = r.between(1.95, 2.05); ch3n_new = r.between(1.018, 1.050) | r.between(2.025, 2.050)
    pid = gly['Protein ID']
    out = {}
    if label == 'original':
        out['original: O-GlcNAc (299/528)'] = set(pid[s.isin(GLC)])
        out['original: O-GalNAc all (326/555)'] = set(pid[s.isin(GAL)])
        out['original: O-GalNAc exact mass (oxime species)'] = set(pid[s.isin(GAL) & exact])
        out['original: O-GalNAc +2.01 band (CH3N species)'] = set(pid[s.isin(GAL) & ch3n_old])
    else:
        out['formyl search: O-GlcNAc (299/528)'] = set(pid[s.isin(GLC)])
        out['formyl search: O-GlcNAc+formyl exact mass'] = set(pid[s.isin(GLC_F) & exact])
        out['formyl search: O-GlcNAc+formyl +1.03/+2.035 bands (CH3N O-GalNAc species)'] = set(pid[s.isin(GLC_F) & ch3n_new])
        out['formyl search: O-GalNAc (326/555)'] = set(pid[s.isin(GAL)])
        out['formyl search: O-GalNAc+formyl (354/583, +56 family)'] = set(pid[s.isin(GAL_F)])
    return out


def exclusive_sets(gly: pd.DataFrame, gal_mask, glc_mask) -> dict[str, set]:
    pid = gly['Protein ID']
    a, b = set(pid[glc_mask]), set(pid[gal_mask])
    return {'exclusive O-GlcNAc': a - b, 'exclusive O-GalNAc': b - a, 'dual': a & b}


def fetch_uniprot(accs: list[str], cache: Path) -> pd.DataFrame:
    if cache.exists():
        df = pd.read_csv(cache, sep='\t'); have = set(df['accession'])
        missing = [a for a in accs if a not in have]
    else:
        df = pd.DataFrame(); missing = list(accs)
    rows = []
    fields = 'accession,gene_primary,protein_name,ft_signal,ft_transmem,ft_topo_dom,cc_subcellular_location,keyword'
    for i in range(0, len(missing), 100):
        chunk = missing[i:i + 100]
        q = ' OR '.join(f'accession:{a}' for a in chunk)
        got = set()
        for e in up.search(q, fields=fields, size=500):
            acc = e.get('primaryAccession'); got.add(acc)
            feats = up.features(acc, entry_json=e)
            has_signal = any(f['type'] == 'Signal' for f in feats)
            has_tm = any(f['type'] == 'Transmembrane' for f in feats)
            has_extra = any(f['type'] == 'Topological domain' and re.search('extracellular|lumen|luminal', f['description'].lower()) for f in feats)
            locs = []
            for c in e.get('comments', []):
                if c.get('commentType') == 'SUBCELLULAR LOCATION':
                    locs += [l['location']['value'] for l in c.get('subcellularLocations', []) if 'location' in l]
            kws = [k['name'] for k in e.get('keywords', [])]
            genes = [g.get('geneName', {}).get('value') for g in e.get('genes', [])]
            name = (e.get('proteinDescription', {}).get('recommendedName', {}) or {}).get('fullName', {}).get('value', '')
            rows.append({'accession': acc, 'gene': genes[0] if genes else '', 'protein_name': name,
                         'has_signal': has_signal, 'has_tm': has_tm, 'has_extracellular': has_extra,
                         'secretory': has_signal or has_tm or has_extra,
                         'uniprot_nucleus': any(re.search(r'\bNucle|Chromosome', l) for l in locs),
                         'uniprot_secreted': any(l.startswith('Secreted') for l in locs),
                         'uniprot_locations': '; '.join(sorted(set(locs))), 'keywords': '; '.join(kws)})
        for a in chunk:
            if a not in got:
                rows.append({'accession': a, 'gene': '', 'protein_name': '', 'has_signal': None, 'has_tm': None, 'has_extracellular': None,
                             'secretory': None, 'uniprot_nucleus': None, 'uniprot_secreted': None, 'uniprot_locations': '', 'keywords': ''})
        print(f'  UniProt: {min(i + 100, len(missing))}/{len(missing)} fetched', flush=True)
    if rows:
        df = pd.concat([df, pd.DataFrame(rows)], ignore_index=True)
        cache.parent.mkdir(parents=True, exist_ok=True); df.to_csv(cache, sep='\t', index=False)
    return df.set_index('accession')


def hpa_table() -> pd.DataFrame:
    h = pd.read_csv(HPA, sep='\t').drop_duplicates('Gene name').set_index('Gene name')
    main = h['Main location'].fillna('').str.split(';')
    return pd.DataFrame({'hpa_nuclear': main.map(lambda L: any(x in HPA_NUCLEAR for x in L)),
                         'hpa_secretory_pathway': main.map(lambda L: any(x in HPA_SECRETORY for x in L)),
                         'hpa_cytosol': main.map(lambda L: 'Cytosol' in L),
                         'hpa_main_location': h['Main location'].fillna('')})


def summarise(sets: dict[str, set], ann: pd.DataFrame, hpa: pd.DataFrame, gene_of: dict) -> pd.DataFrame:
    rows = []
    for name, ids in sets.items():
        a = ann.reindex(list(ids)); a = a[a['secretory'].notna()]
        genes = [gene_of.get(i) or a.loc[i, 'gene'] if i in a.index else gene_of.get(i) for i in ids]
        hh = hpa.reindex([g for g in genes if g]); hh = hh[hh['hpa_nuclear'].notna()]
        rows.append({'group': name, 'proteins': len(ids),
                     'secretory (signal/TM/extracellular) %': round(100 * a['secretory'].mean(), 1),
                     'UniProt nucleus %': round(100 * a['uniprot_nucleus'].mean(), 1),
                     'UniProt secreted %': round(100 * a['uniprot_secreted'].mean(), 1),
                     'HPA nuclear %': round(100 * hh['hpa_nuclear'].mean(), 1), 'HPA secretory pathway %': round(100 * hh['hpa_secretory_pathway'].mean(), 1),
                     'HPA cytosol %': round(100 * hh['hpa_cytosol'].mean(), 1), 'HPA n': len(hh)})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--old', default=OLD); ap.add_argument('--new', default=NEW); ap.add_argument('--out', default=DEFAULT_OUT)
    a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    _, go = load(a.old); _, gn = load(a.new)
    go, gn = bonafide(go), bonafide(gn)
    print(f'bona-fide glyco PSMs: original {len(go):,}, formyl search {len(gn):,}')
    sets = groups(go, 'original') | groups(gn, 'new')
    so = go[COMP].str.split(' % ').str[-1]; sn = gn[COMP].str.split(' % ').str[-1]; rn = gn['res']
    excl = {}
    for k, v in exclusive_sets(go, so.isin(GAL), so.isin(GLC)).items(): excl[f'original: {k}'] = v
    for k, v in exclusive_sets(gn, sn.isin(GAL | GAL_F), sn.isin(GLC | GLC_F)).items(): excl[f'formyl search, by label: {k}'] = v
    corrected_gal = sn.isin(GAL) | (sn.isin(GLC_F) & (rn.between(1.018, 1.050) | rn.between(2.025, 2.050)))
    corrected_glc = sn.isin(GLC) | (sn.isin(GLC_F) & (rn.abs() < 0.03))
    for k, v in exclusive_sets(gn, corrected_gal, corrected_glc).items(): excl[f'formyl search, residual-corrected: {k}'] = v
    accs = sorted(set().union(*sets.values(), *excl.values()))
    ann = fetch_uniprot(accs, out / 'uniprot_annotations.tsv')
    hpa = hpa_table()
    gene_of = dict(zip(pd.concat([go, gn])['Protein ID'], pd.concat([go, gn])['Gene']))
    t1 = summarise(sets, ann, hpa, gene_of); t2 = summarise(excl, ann, hpa, gene_of)
    # overlaps of the original O-GalNAc proteins with the new groups
    og = sets['original: O-GalNAc all (326/555)']
    ov = pd.DataFrame([{'new group': k, 'shared with original O-GalNAc proteins': len(v & og), 'of new group': len(v), 'of original O-GalNAc': len(og)}
                       for k, v in sets.items() if k.startswith('formyl search')])
    md = ['# Subcellular annotation: O-GlcNAc vs O-GalNAc proteins, original vs formyl-offset search (Jurkat, bona-fide PSMs)', '',
          'Groups are composition x precursor-mass residual. "CH3N species" = the dominant O-GalNAc species at +29.03 over the O-GlcNAc tag, '
          'which the original search matched as O-GalNAc with a +2 isotope error and the formyl search matched as "O-GlcNAc + formyl" with a +1 isotope error.', '',
          '## By composition group', '', t1.to_markdown(index=False), '',
          '## Exclusive / dual classification (as in glycoprotein_classification.R)', '', t2.to_markdown(index=False), '',
          '## Where the original O-GalNAc proteins are in the formyl search', '', ov.to_markdown(index=False), '',
          f'Annotation: UniProt REST (fetched {pd.Timestamp.today().date()}), HPA subcellular_location.tsv (data_source/reference). '
          f'Per-protein table: `uniprot_annotations.tsv`; group membership: `protein_groups.tsv`.']
    (out / 'localization_summary.md').write_text('\n'.join(md))
    pd.DataFrame([{'group': k, 'accession': acc, 'gene': gene_of.get(acc, '')} for k, v in {**sets, **excl}.items() for acc in sorted(v)]).to_csv(out / 'protein_groups.tsv', sep='\t', index=False)
    print('\n'.join(md))


if __name__ == '__main__':
    main()
