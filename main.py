#!/usr/bin/env python3
"""main.py -- replicates the computed findings of the paper

    Carrying a principal component forward: eigentrails through dated covariance matrices
    (Gabriel L. S. Bontemps)

by running the paper's scripts, each in its checking mode. One virtual environment holds everything: CPython 3.14
with the three packages of requirements.txt. From this folder:

    python3.14 -m venv .venv
    . .venv/bin/activate                         (Windows: .venv\\Scripts\\activate)
    python -m pip install -r requirements.txt
    python main.py

or in one command, which creates .venv, installs requirements.txt in it and runs this file there:

    python3.14 main.py --venv

Options
    --list             print the steps and exit
    --only WORD ...    run only the steps whose script name contains one of the words
    --allow-missing    run although a package is missing; the steps that need it are reported SKIP
    --no-verify        do not compare the files with SHA256SUMS before running
    --timeout SECONDS  limit for one step (default 3600)
    --venv             as above

Each step prints one line: PASS, FAIL or SKIP, the seconds it took, the script, and where the paper uses it. The
exit status is 0 only if every step that was run passed. docs/REPLICATION.md says what is compared, with what
tolerance, and what a PASS establishes. Nothing here needs the network once the environment is installed. The run
ends by putting every stored file back as it was, also after an error.
"""
import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent
PYTHON_NEEDED = (3, 14)                       # EigenTrail 0.3.0 is built for CPython 3.14 only
STEPS = [                                      # (script, arguments, where the paper uses it); the list of Supplement B4
    ('replay/bypass_check.py', [], 'S2.1; any Python 3, no packages'),
    ('replay/two_terminals.py', ['--eigentrail', '--check'], 'S4'),
    ('replay/crossing13.py', ['--eigentrail', '--check'], 'Sections 1, 2, 4, 5; S5'),
    ('replay/term_structure.py', ['--eigentrail', '--check'], 'T1'),
    ('replay/ts_tables.py', ['--check'], 'Table T1'),
    ('replay/ts_tables_v9.py', ['--check'], 'Tables T2 and T3'),
    ('replay/break1985.py', ['--check'], 'T1 (Table T4)'),
    ('replay/tailflip13.py', ['--check'], 'Section 5.3, S5'),
    ('replay/signed13.py', ['--check'], 'Section 5.3, S2.3, S5'),
    ('replay/geometry.py', ['--check'], 'Sections 4 and 9; S2.2, S2.5, S2.6'),
    ('replay/geometry_bridge.py', ['--check'], 'Section 3, S3.5 (SciPy; two minutes)'),
    ('replay/proposition_checks.py', [], 'B1.1 (SciPy; a few minutes)'),
    ('replay/carried_checks.py', ['--check'], 'B1.2'),
    ('replay/edge_cases.py', ['--eigentrail', '--check'], 'B4: ties, one line, no route'),
    ('replay/tendate_eigentrail.py', [], 'Section 8, B3.1'),
    ('replay/family_from_eigentrail.py', ['--check'], 'Section 8, B3.2'),
    ('replay/uncertain13.py', ['--check'], 'Section 6.2, S6'),
    ('replay/datadriven.py', ['--check'], 'Sections 2, 4, 5, 9; S2.3, S5, T1'),
    ('replay/datadriven_regions.py', ['--check'], 'Section 6.2, S6'),
    ('replay/pc1_control.py', ['--check'], 'T1'),
    ('replay/edges13.py', ['--check'], 'Figure 3, S5'),
    ('replay/experiment/radii.py', ['--check'], 'Section 7, S7, B2'),
    ('replay/experiment/margins.py', [], 'S7, B2'),
    ('replay/experiment/experiment_run.py', ['--check'], 'Section 7, S7, B2'),
    ('replay/experiment/experiment_score.py', [], 'S7, B2'),
    ('replay/numbers_v9.py', ['--check'], 'every number; Tables 1, S5, B1-B3'),
]
WATCHED = ('replay', 'data', 'numbers_v9.tex')            # what a step may read or rewrite
READ_BY_THE_RUN = WATCHED + ('requirements.txt', 'main.py')   # a listed file here that is not the file listed stops the run
PRINTED = {'replay/tendate_eigentrail.py': 'replay/tendate_out.txt'}   # a script that prints: its stored output
TOLERANCE = 1e-9                               # for a float of a rewritten JSON file, relative, and absolute below one
NUMBER = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')
ABOUT_THE_CHECK = re.compile(r'reproduc|equal|check|holds|identical|verified', re.I)
STORED = {}                                    # files a step rewrote: their stored content, put back at the end


def pinned():
    """The packages of requirements.txt and their versions."""
    out = {}
    for line in (ROOT / 'requirements.txt').read_text().splitlines():
        m = re.match(r'\s*([A-Za-z0-9_.-]+)==([^\s#]+)', line)
        if m:
            out[m.group(1).lower()] = m.group(2)
    return out


def shown(path):
    """A path as printed: from this folder when it is inside it."""
    try:
        return pathlib.Path(path).relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def environment():
    """Prints the interpreter and the packages; returns the packages that are missing."""
    in_venv = sys.prefix != sys.base_prefix
    print('python %s at %s%s' % (sys.version.split()[0], shown(sys.executable), ' (virtual environment)' if in_venv else ''))
    missing, other = [], []
    for name, want in pinned().items():
        try:
            have = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            have = None
        if have is None:
            missing.append(name)
        elif have != want:
            other.append(name)
        print('  %-11s %-10s requirements.txt: %s' % (name, have or 'missing', want))
    if sys.version_info[:2] != PYTHON_NEEDED:
        print('  note: EigenTrail 0.3.0 is built for CPython %d.%d; this is %d.%d' % (PYTHON_NEEDED + sys.version_info[:2]))
    if other:
        print('  note: not the versions of requirements.txt: ' + ', '.join(other))
    return missing


def checksums():
    """The listed files that are missing or do not have the checksum SHA256SUMS lists for them, in two lists: those
    the run reads (the scripts and their stored outputs, the data, the registry, requirements.txt and this file),
    and the others (documents and figures, which no step reads). None if there is no list."""
    listing = ROOT / 'SHA256SUMS'
    if not listing.exists():
        return None
    read, other = [], []
    for line in listing.read_text().splitlines():
        if not line.strip():
            continue
        digest, name = line.split(None, 1)
        name = name.strip()
        p = ROOT / name
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            (read if name.split('/')[0] in READ_BY_THE_RUN else other).append(name)
    return read, other


def in_venv(rest):
    """Creates .venv if it is not there, installs requirements.txt in it, and runs this file there."""
    venv = ROOT / '.venv'
    python = venv / ('Scripts' if os.name == 'nt' else 'bin') / ('python.exe' if os.name == 'nt' else 'python')
    if not python.exists():
        if sys.version_info[:2] != PYTHON_NEEDED:
            sys.exit('run this with CPython %d.%d, for example: python%d.%d main.py --venv' % (PYTHON_NEEDED * 2))
        print('creating %s with python %s' % (shown(venv), sys.version.split()[0]), flush=True)
        subprocess.run([sys.executable, '-m', 'venv', str(venv)], check=True)
    print('installing requirements.txt in %s' % shown(venv), flush=True)
    subprocess.run([str(python), '-m', 'pip', 'install', '--quiet', '--disable-pip-version-check', '-r',
                    str(ROOT / 'requirements.txt')], check=True)
    return subprocess.run([str(python), str(ROOT / 'main.py'), *rest]).returncode


def snapshot():
    """Contents and modification times of the watched files."""
    files = {}
    for name in WATCHED:
        top = ROOT / name
        for p in ([top] if top.is_file() else sorted(top.rglob('*'))):
            if p.is_file() and '__pycache__' not in p.parts:
                files[p] = (p.read_bytes(), p.stat().st_mtime_ns)
    return files


def close(a, b):
    return a == b or abs(a - b) <= TOLERANCE * max(1.0, abs(a), abs(b))


def json_difference(a, b, where='', seen=None):
    """Where two parsed JSON values first differ, or None. Keys, lengths, strings, integers and booleans must be
    equal; two floats may differ by TOLERANCE. seen collects (difference, where) for the floats that differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            return '%s: keys differ' % (where or '/')
        return next((d for d in (json_difference(a[k], b[k], '%s/%s' % (where, k), seen) for k in a) if d), None)
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return '%s: lengths differ' % (where or '/')
        return next((d for d in (json_difference(x, y, '%s/%d' % (where, i), seen) for i, (x, y) in enumerate(zip(a, b))) if d), None)
    if isinstance(a, float) and isinstance(b, float):
        if a != b and seen is not None:
            seen.append((abs(a - b), where))
        return None if close(a, b) else '%s: %r stored, %r computed' % (where, a, b)
    return None if type(a) is type(b) and a == b else '%s: %r stored, %r computed' % (where, a, b)


def compare_file(path, stored, fresh):
    """(agrees, remark) for a file a script rewrote. A JSON file: structure, strings, integers and booleans equal,
    floats within TOLERANCE, and the remark names the largest difference. Any other file: equal byte for byte."""
    name = shown(path)
    if stored == fresh:
        return True, '%s rewritten, equal byte for byte' % name
    if path.suffix == '.json':
        try:
            a, b = json.loads(stored), json.loads(fresh)
        except ValueError:
            return False, '%s rewritten and no longer the stored JSON' % name
        seen = []
        d = json_difference(a, b, seen=seen)
        if d:
            return False, '%s differs from the stored file at %s' % (name, d)
        gap, where = max(seen) if seen else (0.0, '')
        return True, '%s rewritten: text, counts and structure equal; %d floats differ, the largest by %.1e at %s' % (name, len(seen), gap, where)
    old, new = stored.decode('utf-8', 'replace').splitlines(), fresh.decode('utf-8', 'replace').splitlines()
    line = next((i + 1 for i, (x, y) in enumerate(zip(old, new)) if x != y), min(len(old), len(new)) + 1)
    return False, '%s differs from the stored file at line %d' % (name, line)


def same_text(a, b):
    """'equal', 'equal to 1e-9' (same text, every number within a relative 1e-9), or None."""
    a, b = a.strip(), b.strip()
    if a == b:
        return 'equal'
    na, nb = NUMBER.findall(a), NUMBER.findall(b)
    if NUMBER.split(a) != NUMBER.split(b) or len(na) != len(nb):
        return None
    if all(x == y or math.isclose(float(x), float(y), rel_tol=TOLERANCE, abs_tol=1e-12) for x, y in zip(na, nb)):
        return 'equal to 1e-9'
    return None


def call(script, args, timeout):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    # a script imports the modules beside it: name its folder, so that this also holds where Python is told not to
    # put a script's folder on its path (PYTHONSAFEPATH)
    env['PYTHONPATH'] = os.pathsep.join([str((ROOT / script).parent)] + [x for x in [os.environ.get('PYTHONPATH')] if x])
    return subprocess.run([sys.executable, script, *args], cwd=ROOT, env=env, capture_output=True, text=True, timeout=timeout)


def said(r, failed=False):
    """The line of a script's output to show: its last line if it failed, else its last line about the check."""
    lines = [x.strip() for x in ((r.stderr.strip() or r.stdout) if failed else r.stdout).splitlines() if x.strip()]
    if not failed:
        lines = [x for x in lines if ABOUT_THE_CHECK.search(x)]
    return lines[-1][:200] if lines else ''


def run(script, args, timeout, allow_missing, packages):
    """Runs one step. Returns (verdict, remark). A file the script rewrites is compared with the stored file; if it
    agrees it stays for the steps that follow, which then read what was computed here, and if not the stored file
    is put back at once. Every stored file is put back at the end of the run (restore)."""
    before = snapshot()
    try:
        r = call(script, args, timeout)
    except subprocess.TimeoutExpired:
        r = None
    after = snapshot()
    rewritten = [p for p in before if p in after and after[p][1] != before[p][1]]
    gone = [p for p in before if p not in after]
    new = [p for p in after if p not in before]
    for p in rewritten + gone:
        STORED.setdefault(p, before[p][0])
    verdict, remarks = 'PASS', []
    for p in gone:
        verdict = 'FAIL'
        remarks.append('%s removed' % shown(p))
    for p in rewritten:
        agrees, remark = compare_file(p, STORED[p], after[p][0])
        remarks.append(remark)
        if not agrees:
            verdict = 'FAIL'
            p.write_bytes(STORED[p])
    if r is None:
        verdict, remarks = 'FAIL', ['no result after %d s' % timeout] + remarks
    elif r.returncode != 0:
        m = re.search(r"No module named '([\w.]+)'", r.stderr)
        if m and allow_missing and m.group(1).split('.')[0] in packages:
            verdict, remarks = 'SKIP', ['needs ' + m.group(1).split('.')[0]]
        else:
            verdict, remarks = 'FAIL', ['exit status %d: %s' % (r.returncode, said(r, failed=True))] + remarks
    else:
        if script in PRINTED:                                   # a script that prints: compare with its stored output
            how = same_text(r.stdout, (ROOT / PRINTED[script]).read_text())
            if how is None:
                verdict = 'FAIL'
            remarks.append('prints %s' % ('what %s holds (%s)' % (PRINTED[script], how) if how else
                                         'something other than ' + PRINTED[script]))
        if not remarks:
            remarks.append(said(r))
    if new:
        remarks.append('left new file ' + ', '.join(shown(p) for p in new))
    return verdict, '; '.join(x for x in remarks if x)


def restore():
    """Puts back the stored content of every file a step rewrote or removed."""
    for p, content in STORED.items():
        if not p.is_file() or p.read_bytes() != content:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(content)


def main():
    ap = argparse.ArgumentParser(description='Replicates the computed findings of the paper by running its scripts.')
    ap.add_argument('--list', action='store_true', help='print the steps and exit')
    ap.add_argument('--only', nargs='+', metavar='WORD', help='run only the steps whose script name contains a word')
    ap.add_argument('--allow-missing', action='store_true', help='report SKIP for steps whose package is missing')
    ap.add_argument('--no-verify', action='store_true', help='do not compare the files with SHA256SUMS before running')
    ap.add_argument('--timeout', type=int, default=3600, metavar='SECONDS', help='limit for one step')
    ap.add_argument('--venv', action='store_true', help='create .venv, install requirements.txt, run there')
    a = ap.parse_args()
    if a.venv:
        return in_venv([x for x in sys.argv[1:] if x != '--venv'])
    steps = [s for s in STEPS if not a.only or any(w in s[0] for w in a.only)]
    if a.list:
        for i, (script, args, what) in enumerate(steps, 1):
            print('%2d  %-52s %s' % (i, ' '.join([script] + args), what))
        return 0
    print('Carrying a principal component forward: eigentrails through dated covariance matrices')
    print('replication of the computed findings: %d steps' % len(steps))
    missing = environment()
    if missing and not a.allow_missing:
        print('\nmissing: %s. Install the environment first:\n'
              '    python3.14 -m venv .venv\n    . .venv/bin/activate\n    python -m pip install -r requirements.txt\n'
              'or, in one command:\n    python3.14 main.py --venv\nWith --allow-missing, the steps that need a missing package are skipped.'
              % ', '.join(missing))
        return 2
    if not a.no_verify:
        bad = checksums()
        if bad is None:
            print('SHA256SUMS: not found, nothing verified')
        else:
            read, other = bad
            few = lambda names: ', '.join(names[:5]) + (' ...' if len(names) > 5 else '')
            if other:
                print('SHA256SUMS: note: %d listed files that no step reads are missing or changed: %s' % (len(other), few(other)))
            if read:
                print('SHA256SUMS: %d listed files that the steps read are missing or changed: %s\n'
                      'Restore them, or run with --no-verify.' % (len(read), few(read)))
                return 3
            print('SHA256SUMS: every listed file that the steps read verified' if other else 'SHA256SUMS: every listed file verified')
    print()
    count, t_all = {'PASS': 0, 'FAIL': 0, 'SKIP': 0}, time.time()
    try:
        for i, (script, args, what) in enumerate(steps, 1):
            t0 = time.time()
            verdict, remark = run(script, args, a.timeout, a.allow_missing, set(pinned()))
            count[verdict] += 1
            print('%2d/%d  %s %6.1f s  %-46s %s' % (i, len(steps), verdict, time.time() - t0, ' '.join([script] + args), what), flush=True)
            if remark:
                print('         %s' % remark, flush=True)
    finally:
        restore()
    print('\n%d steps: %d PASS, %d FAIL, %d SKIP in %.0f s' % (len(steps), count['PASS'], count['FAIL'], count['SKIP'], time.time() - t_all))
    return 0 if count['FAIL'] == 0 and count['PASS'] > 0 else 1


if __name__ == '__main__':
    sys.exit(main())
