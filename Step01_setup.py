#!/usr/bin/env python3
"""
BuDDI Step01 - set up a run.

Asks for (or takes on the command line):
  * the sample key (REQUIRED): tab-separated text, header row, one row per image
      column 1   REQUIRED  pixel size in um per pixel, measured for your microscope and camera
      column 2   REQUIRED  ID matching the image file name (101 for 101.tif); unique
      pregnant   OPTIONAL  yes / no per sample; sets pregnancy or non-pregnancy mode
                           (see BuDDI.py). Without this column Step01
                           asks once for the whole run (or use --pregnant yes|no).
      others     OPTIONAL  any columns (genotype, age, group, ...), copied into every output
  * one or more batch folders of images (REQUIRED): brightfield RGB TIFFs named <ID>.tif
  * where to write results, and SLURM resources (defaults suggested from the image sizes)

Batches are split by pixel size and by pregnancy mode, so every SLURM task runs one of each.
Pixel sizes outside the tested range (2.0-3.0 um/px) give a warning that must be confirmed.
It checks every image against the key, shows the pixel sizes for confirmation, then writes a frozen copy of
everything into <run>/config/ so Step02 (and anyone re-running later) uses exactly the same
inputs. A non-interactive re-run command is saved as <run>/config/rerun_Step01.sh.

    python Step01_setup.py                       # interactive
    python Step01_setup.py --key k.tsv --batch DIR1 --batch DIR2 --out RUN --yes
Then:
    bash Step02_run_BuDDI.sh RUN
"""
import argparse
import glob
import math
import os
import shlex
import shutil
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from BuDDI import (BUDDI_VERSION, gland_name, key_modes, md5, preg_column, read_key,  # noqa: E402
                   scale_warning)

try:  # tab-completion of paths at the prompts
    import readline
    readline.set_completer_delims('\t\n')
    readline.parse_and_bind('tab: complete')

    def _complete(text, state):
        t = os.path.expanduser(text.replace('\\ ', ' ').strip('\'"'))
        hits = [h + ('/' if os.path.isdir(h) else '') for h in glob.glob(t + '*')]
        return hits[state] if state < len(hits) else None
    readline.set_completer(_complete)
except ImportError:
    pass


def clean_path(s):
    """Accept paths pasted from a shell: quoted, or with backslash-escaped spaces."""
    s = s.strip()
    if len(s) > 1 and s[0] == s[-1] and s[0] in '\'"':
        s = s[1:-1]
    return os.path.abspath(os.path.expanduser(s.replace('\\ ', ' ')))


def ask(prompt, default=None, must_exist=None, kind=str):
    while True:
        v = input(f'{prompt}' + (f' [{default}]' if default not in (None, '') else '') + ': ').strip()
        if default is not None and (not v or v.lower() in ('y', 'yes')):
            v = str(default)          # Enter or "y" accepts the default
        if not v:
            print('  (required)'); continue
        if kind is int:
            if v.isdigit() and int(v) > 0:
                return int(v)
            print('  Please enter a whole number (or press Enter for the default).'); continue
        if kind == 'time':
            if __import__('re').fullmatch(r'(\d+-)?\d{1,3}:\d{2}:\d{2}', v):
                return v
            print('  Please use HH:MM:SS (or press Enter for the default).'); continue
        if must_exist:
            p = clean_path(v)
            if (must_exist == 'file' and os.path.isfile(p)) or (must_exist == 'dir' and os.path.isdir(p)):
                return p
            print(f'  Not found: {p}'); continue
        return v


def list_images(d):
    return sorted(f for f in glob.glob(os.path.join(glob.escape(d), '*'))
                  if f.lower().endswith(('.tif', '.tiff')) and os.path.isfile(f))


def image_mpx(f):
    try:
        import tifffile
        with tifffile.TiffFile(f) as t:
            sh = t.pages[0].shape
        return sh[0] * sh[1] / 1e6 if sh[-1] in (3, 4) else sh[-1] * sh[-2] / 1e6
    except Exception:
        return float('nan')


def safe(s):
    return ''.join(c if c.isalnum() or c in '-.' else '_' for c in s).strip('_')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--key', help='REQUIRED sample key TSV: col 1 pixel size (um per pixel), col 2 ID, '
                                  'optional "pregnant" (yes/no) and any other columns')
    ap.add_argument('--batch', action='append', help='REQUIRED image folder (repeat for several batches)')
    ap.add_argument('--out', help='run folder (results, logs, config)')
    ap.add_argument('--group-col', help='optional key column for the per-batch group figure ("none" to skip)')
    ap.add_argument('--pregnant', choices=['yes', 'no'], type=str.lower,
                    help='pregnancy mode for every sample; required (or asked) only when the key has no "pregnant" column')
    ap.add_argument('--workers', type=int, help='images analysed in parallel per batch (= CPUs per SLURM task)')
    ap.add_argument('--mem-per-worker', type=int, help='GB of RAM per worker')
    ap.add_argument('--time', help='SLURM time limit per batch, e.g. 12:00:00')
    ap.add_argument('--partition', help='SLURM partition ("" = cluster default)')
    ap.add_argument('--python', help='python executable for the jobs (default: the one running this script)')
    ap.add_argument('--yes', action='store_true', help='do not ask for confirmation')
    a = ap.parse_args()
    inter = sys.stdin.isatty() and not a.yes

    print(f'\n=== BuDDI {BUDDI_VERSION} - Step01 setup ===  (Tab completes paths)\n')
    key_f = clean_path(a.key) if a.key else ask('Sample key file (TSV: pixel size in um/px, ID, extra columns...)', must_exist='file')
    key = read_key(key_f)
    extra = list(key.columns[2:])
    print(f'  key: {len(key)} samples; extra columns kept in outputs: {", ".join(extra) or "(none)"}')
    # pregnancy mode: key column "pregnant" (yes/no) per sample, else one answer for the whole run
    modes = key_modes(key, key_f)
    if modes is not None:
        if a.pregnant:
            print(f'  note: --pregnant ignored; the key\'s "{preg_column(key)}" column sets the mode per sample')
        a.pregnant = None
        n_p = sum(modes.values())
        print(f'  pregnancy mode from key column "{preg_column(key)}": {n_p} pregnant, {len(modes) - n_p} not pregnant')
    else:
        if a.pregnant is None:
            if not inter:
                sys.exit('The key has no "pregnant" column. Add one (yes/no per sample) or give --pregnant yes|no.')
            while True:
                v = input('  The key has no "pregnant" column. Are ALL these glands from pregnant mice? [y/n]: ').strip().lower()
                if v in ('y', 'yes', 'n', 'no'):
                    a.pregnant = 'yes' if v.startswith('y') else 'no'; break
                print('  Please answer y or n.')
        modes = {g: a.pregnant == 'yes' for g in key.gland}
        print(f'  pregnancy mode for every sample: {a.pregnant}')

    batches = [clean_path(b) for b in (a.batch or [])]
    if not batches:
        print('\nImage batch folders - one per line, empty line when done:')
        while True:
            v = input(f'  batch {len(batches) + 1}: ').strip()
            if not v:
                if batches: break
                print('  (at least one)'); continue
            p = clean_path(v)
            if os.path.isdir(p): batches.append(p)
            else: print(f'  Not a folder: {p}')
    for b in batches:
        if not os.path.isdir(b):
            sys.exit(f'Not a folder: {b}')

    default_out = os.path.join(os.getcwd(), 'runs', time.strftime('BuDDI_%Y%m%d_%H%M'))
    out = clean_path(a.out) if a.out else clean_path(ask('\nRun folder (results, logs, config)', default_out))
    if a.group_col is not None:
        group_col = '' if a.group_col.lower() == 'none' else a.group_col
    elif inter and extra:
        g = ask(f'Key column for the group figure/stats ({", ".join(extra)}, or none)',
                'group' if 'group' in extra else 'none')
        group_col = '' if g.lower() == 'none' else g
    else:
        group_col = 'group' if 'group' in extra else ''
    if group_col and group_col not in extra:
        sys.exit(f'"{group_col}" is not a column of the key ({", ".join(extra)})')

    # ---------------------------------------------------------------- match images to the key
    kidx = key.set_index('gland')
    tasks, seen, problems = [], {}, False
    print('\nChecking images against the key...')
    for b in batches:
        imgs = list_images(b)
        bname = safe(os.path.basename(b))
        by_mag, nokey = {}, []
        for f in imgs:
            g = gland_name(f)
            if g in seen:
                print(f'  ERROR  ID {g} found twice:\n         {seen[g]}\n         {f}'); problems = True
            seen[g] = f
            if g not in kidx.index:
                nokey.append(os.path.basename(f)); continue
            by_mag.setdefault((float(kidx.at[g, 'um_per_px']), modes[g]), []).append(f)
        print(f'\n  {b}\n    {len(imgs)} images, {len(imgs) - len(nokey)} in key')
        if nokey:
            print(f'    NOT IN KEY (will be skipped): {", ".join(nokey)}')
        n_mags = len({m for m, _ in by_mag}); n_modes = len({pm for _, pm in by_mag})
        for (um, preg), fs in sorted(by_mag.items()):
            mpx = max(image_mpx(f) for f in fs)
            name = bname + (f'_{um:g}um' if n_mags > 1 else '') + (('_pregnant' if preg else '_nonpregnant') if n_modes > 1 else '')
            tasks.append(dict(batch=name, um_per_px=um, files=fs, input_dir=b, mpx=mpx,
                              pregnant='yes' if preg else 'no'))
            print(f'    -> task {len(tasks)}: {name}  {len(fs)} images at {um:g} um/px, '
                  f'{"PREGNANCY" if preg else "non-pregnancy"} mode, largest {mpx:.0f} Mpx')
    missing = sorted(set(key.gland) - set(seen), key=lambda x: (len(x), x))
    if missing:
        print(f'\n  In the key but no image found in these batches ({len(missing)}): {", ".join(missing)}')
    if problems:
        sys.exit('\nFix the errors above and run Step01 again.')
    if not tasks:
        sys.exit('\nNo images matched the key - nothing to run.')

    # ---------------------------------------------------------------- confirm pixel sizes
    # Every rule BuDDI applies is a physical size, so the pixel size changes the counts as well
    # as every length, area and density. Show each pixel size with its image count.
    scale = {}
    for t in tasks:
        scale[t['um_per_px']] = scale.get(t['um_per_px'], 0) + len(t['files'])
    print('\nPixel sizes from the key (um per pixel) - these set every count, length, area and density:')
    for um, n in sorted(scale.items()):
        print(f'    {um:g} um/px: {n} image{"s" if n != 1 else ""}')
    warn = [scale_warning(um) for um in sorted(scale) if scale_warning(um)]
    for w in warn:
        print('  ' + w)
    if len(scale) > 1:
        print('  Note: more than one pixel size. Check each is intended (a typo in one row of the key makes its own group).')
    if inter:
        q_ = 'Are these pixel sizes correct for your microscope and camera? ' + ('[y/N]: ' if warn else '[Y/n]: ')
        ans = input(q_).strip().lower()
        if (warn and ans not in ('y', 'yes')) or (not warn and ans in ('n', 'no')):
            sys.exit('Nothing written. Correct column 1 of the key and run Step01 again.')

    # ---------------------------------------------------------------- SLURM resources
    # Defaults sized from the images. Measured: ~0.06 GB peak RAM and ~2 s per megapixel
    # per image; defaults allow ~2.5x on memory and ~5x on time for dense glands and slow network storage.
    nmax = max(len(t['files']) for t in tasks)
    mpx = max(t['mpx'] for t in tasks)
    mpx = 30.0 if mpx != mpx else mpx                      # header unreadable -> assume 30 Mpx
    workers = a.workers or (ask('\nImages in parallel per batch (CPUs per task)', min(8, nmax), kind=int) if inter else min(8, nmax))
    mem_def = max(4, math.ceil(0.15 * mpx))
    mem = a.mem_per_worker or (ask(f'GB RAM per image/worker (largest image {mpx:.0f} Mpx)', mem_def, kind=int) if inter else mem_def)
    hrs = max(1, math.ceil(math.ceil(nmax / workers) * mpx * 10 / 3600))
    t_def = f'{hrs:02d}:00:00'
    tlim = a.time or (ask('Time limit per batch (HH:MM:SS)', t_def, kind='time') if inter else t_def)
    part = a.partition if a.partition is not None else (input('SLURM partition [cluster default]: ').strip() if inter else '')
    py = a.python or sys.executable

    print(f'\nSummary: {len(tasks)} SLURM array task(s), {sum(len(t["files"]) for t in tasks)} images -> {out}')
    np_ = sum(len(t['files']) for t in tasks if t['pregnant'] == 'yes')
    print(f'         pregnancy mode: {np_} images; non-pregnancy mode: {sum(len(t["files"]) for t in tasks) - np_} images')
    print('         pixel size: ' + ', '.join(f'{u:g} um/px' for u in sorted(scale))
          + ('  (OUTSIDE TESTED RANGE)' if warn else ''))
    print(f'         {workers} CPUs, {workers * mem + 4} GB, {tlim} per task; python = {py}')
    if inter and input('Write this run configuration? [Y/n]: ').strip().lower() in ('n', 'no'):
        sys.exit('Nothing written.')

    # ---------------------------------------------------------------- write frozen config
    cfg = os.path.join(out, 'config')
    if os.path.exists(os.path.join(cfg, 'tasks.tsv')):
        sys.exit(f'{cfg} already holds a configuration - choose a new run folder (runs are never overwritten).')
    os.makedirs(os.path.join(cfg, 'filelists'), exist_ok=True)
    os.makedirs(os.path.join(out, 'logs'), exist_ok=True)
    shutil.copy2(key_f, os.path.join(cfg, 'key.tsv'))
    with open(os.path.join(cfg, 'tasks.tsv'), 'w') as f:
        f.write('task\tbatch\tum_per_px\tn_images\tfile_list\tout_dir\tinput_dir\tpregnant\n')
        for i, t in enumerate(tasks, 1):
            fl = os.path.join(cfg, 'filelists', f'{i:02d}_{t["batch"]}.txt')
            open(fl, 'w').write('\n'.join(t['files']) + '\n')
            od = os.path.join(out, 'results', f'{i:02d}_{t["batch"]}')
            f.write(f'{i}\t{t["batch"]}\t{t["um_per_px"]!r}\t{len(t["files"])}\t{fl}\t{od}\t{t["input_dir"]}\t{t["pregnant"]}\n')
    q = shlex.quote
    with open(os.path.join(cfg, 'settings.sh'), 'w') as f:
        f.write(f'# written by Step01_setup.py ({time.strftime("%Y-%m-%d %H:%M")}), BuDDI {BUDDI_VERSION}\n')
        for k, v in dict(RUN_DIR=out, BUDDI_PY=os.path.join(HERE, 'BuDDI.py'), PYTHON=py, N_TASKS=len(tasks),
                         WORKERS=workers, MEM_GB=workers * mem + 4, TIME_LIMIT=tlim, PARTITION=part,
                         GROUP_COL=group_col, KEY_MD5=md5(key_f)).items():
            f.write(f'{k}={q(str(v))}\n')
    cmd = [py, os.path.join(HERE, 'Step01_setup.py'), '--key', key_f]
    for b in batches:
        cmd += ['--batch', b]
    if a.pregnant:
        cmd += ['--pregnant', a.pregnant]
    cmd += ['--out', out + '_rerun', '--group-col', group_col or 'none', '--workers', str(workers),
            '--mem-per-worker', str(mem), '--time', tlim, '--partition', part, '--yes']
    lines = [' '.join(map(q, cmd[:2]))] + [' '.join(map(q, cmd[i:i + 2])) for i in range(2, len(cmd) - 1, 2)] + ['--yes']
    open(os.path.join(cfg, 'rerun_Step01.sh'), 'w').write('#!/bin/bash\n# recreate this setup in a new folder\n'
                                                           + ' \\\n  '.join(lines) + '\n')
    print(f'\nWrote {cfg}\nNext:  bash {q(os.path.join(HERE, "Step02_run_BuDDI.sh"))} {q(out)}')


if __name__ == '__main__':
    main()