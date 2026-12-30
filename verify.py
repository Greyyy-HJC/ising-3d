"""Replay the new calculations. The inherited N8 programs have separate replay commands."""
from pathlib import Path
import argparse
import subprocess
import sys

base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--n8', action='store_true', help='also run N8 (NumPy 2.0+ and g++ required)')
args = parser.parse_args()
runs = [('B6-surface', 'check_window.py', 'check_window.txt'),
        ('B6-surface', 'check_response.py', 'check_response.txt'),
        ('B6-surface', 'check_bubble.py', 'check_bubble.txt'),
        ('B6-surface', 'check_arm.py', 'check_arm.txt'),
        ('B6-surface', 'check_optimal.py', 'check-optimal.txt'),
        ('B6-window', 'check.py', 'check-output.txt'),
        ('B6-window', 'check_lan.py', 'check_lan.txt'),
        ('B6-window', 'check_scales.py', 'check_scales.txt'),
        ('P3-hierarchy', 'check.py', 'checks.txt'),
        ('B5', 'verify.py', 'checks.txt'),
        ('B6', 'check.py', 'check-output.txt'),
        ('B6-critical', 'verify.py', 'checks.txt'),
        ('P3-moments', 'check.py', 'checks.txt'),
        ('P3', 'check.py', 'checks.txt')]
if args.n8:
    runs += [('N8/shell', 'ratio.py', 'ratio-output.txt'),
             ('N8', 'check.py', 'expected.txt'),
             ('N8', 'crosscheck_shell.py', 'crosscheck_shell.txt'),
             ('N8/alternative', 'check.py', 'expected.txt'),
             ('N8/alternative', 'test_transfer.py', 'test-output.txt')]
for block, script, log in runs:
    folder = base / block
    # The optional site-elimination test imports its adjacent transfer module.
    flags = ['-B'] if script == 'test_transfer.py' else ['-I', '-B']
    run = subprocess.run([sys.executable, *flags, script], cwd=folder,
                         check=True, stdout=subprocess.PIPE, text=True)
    if run.stdout != (folder / log).read_text():
        raise SystemExit(f'{block} output differs from {log}\n{run.stdout}')
    print(block, script, 'passed', flush=True)
print('Finite checks only. Upstream replays and mathematical review are separate.')
