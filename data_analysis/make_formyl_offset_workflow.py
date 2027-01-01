#!/usr/bin/env python3
"""Generate the revised Jurkat EThcD O-Pair TMT workflow with GAO formyl compositions.

Why
---
GAO leaves a +27.994915 (CO, Formyl) side product on the GAO-derived moiety.
The joint O-GlcNAc / O-GalNAc search never declared it, so a formylated
O-GlcNAc peptide (tag 556.280817) is accepted as O-GalNAc (555.296801) with a
+1 isotope error (19 mDa apart), and formylated O-GalNAc peptides (583.291716)
are not identified at all.  This script adds the four formyl-bearing
compositions to every glycan-mass key of the original workflow and changes
nothing else, so old and new searches compare apples to apples.

`Formyl = 27.9949` is already a glycan mod in the FragPipe 24.0 install that ran
the original search (log_2026-01-06_19-45-27.txt, entry 18), so no residue or
mod definition has to be edited for the default output.  The optional
`--with-ch3n` add-on declares the observed +29.0266 O-GalNAc species as a new
mod, which DOES have to be defined in FragPipe first (Glyco tab, "Edit glycan
mod definitions").

Every mass is computed from the constants below; nothing is typed as a sum.

Usage
  python3 data_analysis/make_formyl_offset_workflow.py            # writes the network folder
  python3 data_analysis/make_formyl_offset_workflow.py --dry-run  # print diff only
  python3 data_analysis/make_formyl_offset_workflow.py --ppm 10   # tighter precursor tolerance variant
"""
from __future__ import annotations

import argparse
import difflib
import re
import shutil
from datetime import date
from pathlib import Path

HEXNAT = 299.12297          # click-tag remnant on HexNAz, exactly as the original workflow declares it
TMT = 229.162932            # TMT6plex
GAO_MEO = 27.010899         # CHN, the declared GAO + methoxylamine mass
FORMYL = 27.994915          # CO, UniMod Formyl (entry "Formyl = 27.9949" in FragPipe's glycan mods)
CH3N = 29.026549            # observed O-GalNAc species, optional add-on
H_ATOM = 1.007825           # the original file's oxonium convention is tag + 1.0078 (H atom)
CH3N_MOD_NAME = 'GAO_Methoxylamine_H2'
FORMYL_FOR_TMT = FORMYL - TMT   # -201.168017: an amine that was formylated instead of TMT-labelled
PEPTIDE_FORMYL_ROWS = [f'{FORMYL:.6f},STY,true,1', f'{FORMYL_FOR_TMT:.6f},n^,true,1', f'{FORMYL_FOR_TMT:.6f},K,true,1']

NET = Path('/Volumes/cos-lab-rwu60/Longping/OGlycoTM_Final_Version/OGlycoTM_Jurkat/OGlyco')
DEFAULT_SRC = NET / 'EThcD_OPair_TMT_Search'
DEFAULT_DST = NET / 'EThcD_OPair_TMT_Formyl_Search'

# (composition name, mass) in the order they will be appended
BASE = [
    ('HexNAt(1)', HEXNAT),
    ('HexNAt(1)GAO_Methoxylamine(1)', HEXNAT + GAO_MEO),
    ('HexNAt(1)TMT6plex(1)', HEXNAT + TMT),
    ('HexNAt(1)GAO_Methoxylamine(1)TMT6plex(1)', HEXNAT + GAO_MEO + TMT),
]
FORMYL_SET = [
    ('HexNAt(1)Formyl(1)', HEXNAT + FORMYL),
    ('HexNAt(1)Formyl(1)TMT6plex(1)', HEXNAT + FORMYL + TMT),
    ('HexNAt(1)GAO_Methoxylamine(1)Formyl(1)', HEXNAT + GAO_MEO + FORMYL),
    ('HexNAt(1)GAO_Methoxylamine(1)Formyl(1)TMT6plex(1)', HEXNAT + GAO_MEO + FORMYL + TMT),
]
CH3N_SET = [
    (f'HexNAt(1){CH3N_MOD_NAME}(1)', HEXNAT + CH3N),
    (f'HexNAt(1){CH3N_MOD_NAME}(1)TMT6plex(1)', HEXNAT + CH3N + TMT),
    (f'HexNAt(1){CH3N_MOD_NAME}(1)Formyl(1)', HEXNAT + CH3N + FORMYL),
    (f'HexNAt(1){CH3N_MOD_NAME}(1)Formyl(1)TMT6plex(1)', HEXNAT + CH3N + FORMYL + TMT),
]

KEY_RE = re.compile(r'^([A-Za-z0-9_.\-]+)=(.*)$')


def f6(x: float) -> str:
    return f'{x:.6f}'.rstrip('0').rstrip('.')


NEWLINE = '\n'   # set from the source file so Windows CRLF is preserved


def read_workflow(path: Path) -> tuple[list[str], dict[str, str]]:
    global NEWLINE
    raw = path.read_bytes().decode('utf-8')
    NEWLINE = '\r\n' if '\r\n' in raw else '\n'
    lines = raw.splitlines()
    kv = {}
    for ln in lines:
        m = KEY_RE.match(ln)
        if m:
            kv[m.group(1)] = m.group(2)
    return lines, kv


def known_glycan_names(log_path: Path | None) -> set[str]:
    """Names in the 'Using residue definitions:' block of the original FragPipe log."""
    names = set()
    if log_path and log_path.exists():
        block = False
        for ln in log_path.read_text(errors='replace').splitlines():
            if ln.startswith('Using residue definitions'):
                block = True
                continue
            if block:
                m = re.match(r'\s*\d+: (\S+) = ', ln)
                if m:
                    names.add(m.group(1))
                elif ln.strip() and not ln.startswith('\t'):
                    block = False
    return names


def build_changes(kv: dict[str, str], added: list[tuple[str, float]], dst_name: str,
                  ppm: float | None, peptide_formyl: bool = False) -> dict[str, str]:
    new = {}
    new['msfragger.mass_offsets'] = kv['msfragger.mass_offsets'] + ' ' + ' '.join(f6(m) for _, m in added)
    new['msfragger.Y_type_masses'] = kv['msfragger.Y_type_masses'] + ' ' + ' '.join(f'{m:.4f}' for _, m in added)
    new['msfragger.diagnostic_fragments'] = (kv['msfragger.diagnostic_fragments'] + ' '
                                             + ' '.join(f'{m + H_ATOM:.4f}' for _, m in added))
    new['opair.glyco_db'] = kv['opair.glyco_db'] + ',' + ','.join(n for n, _ in added)
    new['ptmshepherd.glycodatabase'] = kv['ptmshepherd.glycodatabase'] + ',' + ','.join(n for n, _ in added)
    new['workdir'] = kv['workdir'].replace(DEFAULT_SRC.name, dst_name)
    if peptide_formyl:
        new['msfragger.table.var-mods'] = kv['msfragger.table.var-mods'] + '; ' + '; '.join(PEPTIDE_FORMYL_ROWS)
    if ppm is not None:
        new['msfragger.precursor_true_tolerance'] = f6(ppm)
        new['msfragger.precursor_mass_lower'] = f'-{f6(ppm)}'
        new['msfragger.precursor_mass_upper'] = f6(ppm)
        new['opair.ms1_tol'] = f6(ppm)
    return new


def apply(lines: list[str], changes: dict[str, str]) -> list[str]:
    out, seen = [], set()
    for ln in lines:
        m = KEY_RE.match(ln)
        if m and m.group(1) in changes:
            out.append(f'{m.group(1)}={changes[m.group(1)]}')
            seen.add(m.group(1))
        else:
            out.append(ln)
    missing = set(changes) - seen
    if missing:
        raise SystemExit(f'keys not found in source workflow: {sorted(missing)}')
    return out


def mass_table(added: list[tuple[str, float]]) -> str:
    rows = ['| O-Pair composition | offset (Da) | Y_type mass | oxonium (tag + H, m/z) |', '|---|---|---|---|']
    for n, m in added:
        rows.append(f'| `{n}` | {f6(m)} | {m:.4f} | {m + H_ATOM:.4f} |')
    return '\n'.join(rows)


def readme(src: Path, dst: Path, added: list[tuple[str, float]], diff: str, ppm: float | None,
           unknown: set[str], with_ch3n: bool, peptide_formyl: bool = False) -> str:
    alias = HEXNAT + TMT + FORMYL
    txt = f"""# {dst.name} -- revised workflow, generated {date.today().isoformat()}

Generated by `data_analysis/make_formyl_offset_workflow.py` (OGlycoTM repo) from
`{src / 'fragpipe.workflow'}`. Only the glycan-mass keys changed; everything else
(FASTA, enzyme, TMT fixed mods, tolerances{'' if ppm is None else ' except the precursor ppm'}, O-Pair settings, TMT-Integrator) is
identical to the original search, so the two searches compare directly.

## Why

GAO leaves a +{FORMYL} (CO, Formyl) side product on the GAO-derived moiety
(N-terminal profiling project: ~23 % of probe-bearing PSMs). The original search never
declared it. Consequences in the joint O-GlcNAc / O-GalNAc search:

* O-GlcNAc + formyl (+TMT) = {alias:.6f}; O-GalNAc {HEXNAT + GAO_MEO + TMT:.6f} + one 13C =
  {HEXNAT + GAO_MEO + TMT + 1.003355:.6f}. 19.3 mDa apart (7.7 ppm at 2500 Da), so with isotope error 0/1/2
  at 20 ppm the engine files a formylated O-GlcNAc peptide as O-GalNAc with a +1 isotope error.
  In the original Jurkat psm.tsv the O-GalNAc PSMs sitting at that 0.984 Da residual are 31 % N/Q-free
  (deamidation impossible) and 62 % of their peptides are otherwise plain O-GlcNAc peptides.
* O-GalNAc + formyl ({HEXNAT + GAO_MEO + FORMYL + TMT:.6f}) matches nothing and is lost.

Declaring the formyl compositions lets MSFragger and O-Pair separate them.

## Added compositions

{mass_table(added)}

`Formyl` is entry 18 (27.9949) of the glycan mod list in this FragPipe install (see the original
log, "Using residue definitions"). {"The `" + CH3N_MOD_NAME + "` mod is NOT defined yet: add it in the Glyco tab (Edit glycan mod definitions, mass " + f6(CH3N) + ", not labile) before loading this workflow." if with_ch3n else ""}
{"WARNING: names not in the original log's residue/mod list: " + ", ".join(sorted(unknown)) if unknown else "All composition names are in the original log's residue/mod list."}

Oxonium m/z use the original file's convention (tag + 1.0078, the H atom); the proton value
would be 0.5 mDa lower, inside the 20 ppm fragment tolerance.

## Where the formyl sits (alias check on the original search, `alias_check/`)

`data_analysis/gao_formyl_alias_check.py` read the identified spectra of every O-GalNAc PSM in the
0.984 Da residual band and compared their tag oxonium ions with O-GalNAc and O-GlcNAc controls.
Result: the flagged PSMs carry the O-GlcNAc-type tag ion pattern, not the O-GalNAc one; the
formyl-on-sugar ion (557.288 / 328.125) is present in a minority, so most of the +27.9949 sits on the
peptide (as an additive O-formyl, or as a formyl that replaced a missing TMT on the N-terminus or Lys,
net {FORMYL_FOR_TMT:.6f}). Both placements give the same precursor mass as the compositions above, so the
compositions separate the alias by mass either way; the `variant_peptide_formyl/` workflow additionally
models the peptide placement as variable mods (`{'; '.join(PEPTIDE_FORMYL_ROWS)}`) so the site
assignment is structurally right. Tightening the precursor tolerance is not a substitute: the 19.3 mDa
alias stays reachable for 91 % of O-GlcNAc PSMs at 10 ppm, and 5 ppm would drop 5.7 % of good PSMs.

{{alias_summary}}

## Run (Windows FragPipe box, FragPipe 24.0 / MSFragger 4.4)

1. Copy this folder to `D:\\OGlycoTM_Jurkat\\OGlyco\\{dst.name}\\`.
2. FragPipe: load `fragpipe.workflow`, load `fragpipe-files.fp-manifest` (same 24 mzML paths as the
   original; if `D:\\OGlycoTM_Jurkat\\OGlyco\\*.mzML` are gone, use the `.raw` from the network
   `OGlycoTM_Jurkat/` folder, or the `*_calibrated.mzML` there with `calibrate_mass=0`).
3. Same FASTA as before (`2025-06-22-decoys-contam-uniprotkb_Human_AND_human_9606_2025_06_22.fasta.fas`).
4. Output directory = this folder on D:; when done, copy the whole folder back here.
5. Check the log says `Loaded {4 + len(added)} glycans, {4 + len(added)} glycan combinations` and lists
   {5 + len(added)} mass offsets.

Then run `data_analysis/compare_opair_searches.py --old <original psm.tsv> --new <this>/OGlyco/psm.tsv`.

## Diff against the original workflow

```diff
{diff}```
"""
    summ = dst / 'alias_check' / 'alias_check_summary.md'
    if not summ.exists():
        summ = dst.parent / 'alias_check' / 'alias_check_summary.md'
    if summ.exists():
        body = summ.read_text().split('## Verdict by set', 1)[-1]
        block = ('### Verdict by set (from `alias_check/alias_check_summary.md`)\n'
                 + body.split('## Tag oxonium call by set')[0].strip())
    else:
        block = '_alias_check/alias_check_summary.md not found when this README was generated._'
    txt = txt.replace('{alias_summary}', block)
    if peptide_formyl:
        txt = txt.replace('Only the glycan-mass keys changed;',
                          'The glycan-mass keys changed and three variable mods were added (peptide-borne formyl);')
    return txt


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--src', type=Path, default=DEFAULT_SRC, help='original search folder')
    ap.add_argument('--dst', type=Path, default=DEFAULT_DST, help='new search folder to create')
    ap.add_argument('--ppm', type=float, default=None, help='override precursor tolerance (MSFragger + O-Pair)')
    ap.add_argument('--with-ch3n', action='store_true', help=f'also add the {CH3N_MOD_NAME} (+{CH3N}) compositions')
    ap.add_argument('--peptide-formyl', action='store_true',
                    help='also model formyl on the peptide: +27.994915 on S/T/Y and -201.168017 (formyl instead of TMT) on n^ and K as variable mods')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args()

    src_wf = a.src / 'fragpipe.workflow'
    lines, kv = read_workflow(src_wf)
    for name, mass in BASE:      # sanity: the original really declares these four
        assert f6(mass)[:8] in kv['msfragger.mass_offsets'] or f'{mass:.4f}'[:7] in kv['msfragger.mass_offsets'], name
    added = list(FORMYL_SET) + (list(CH3N_SET) if a.with_ch3n else [])
    dst_rel = '\\\\'.join(a.dst.relative_to(NET).parts) if a.dst.is_relative_to(NET) else a.dst.name
    changes = build_changes(kv, added, dst_rel, a.ppm, a.peptide_formyl)
    new_lines = apply(lines, changes)
    diff = ''.join(difflib.unified_diff([l + '\n' for l in lines], [l + '\n' for l in new_lines],
                                        fromfile=str(src_wf), tofile=str(a.dst / 'fragpipe.workflow'), n=0))
    logs = sorted(a.src.glob('log_*.txt'))
    known = known_glycan_names(logs[-1] if logs else None)
    used = set(re.findall(r'([A-Za-z0-9_]+)\(\d+\)', changes['opair.glyco_db']))
    unknown = used - known if known else set()

    print(diff)
    print(mass_table(added))
    if unknown:
        print(f'\nWARNING: not in the FragPipe residue/mod list of the original log: {sorted(unknown)}')
    if a.dry_run:
        return
    a.dst.mkdir(parents=True, exist_ok=True)
    (a.dst / 'fragpipe.workflow').write_bytes((NEWLINE.join(new_lines) + NEWLINE).encode('utf-8'))
    shutil.copy2(a.src / 'fragpipe-files.fp-manifest', a.dst / 'fragpipe-files.fp-manifest')
    (a.dst / 'README_changes.md').write_text(readme(a.src, a.dst, added, diff, a.ppm, unknown, a.with_ch3n, a.peptide_formyl))
    print(f'\nwritten: {a.dst / "fragpipe.workflow"}\n         {a.dst / "fragpipe-files.fp-manifest"}\n         {a.dst / "README_changes.md"}')


if __name__ == '__main__':
    main()
