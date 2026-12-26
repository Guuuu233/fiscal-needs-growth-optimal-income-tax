"""Checks that the certificates and checks report failure (nonzero exit code) when a claim is made false."""
import os
import subprocess
import sys
import tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [('certify_discrete', "d[1]>0,'signs", "d[1]<0,'signs", ['100'], 'wrong sign for the middle type'),
         ('certify_discrete', "rad=A('1e-", "rad=A('1e-9", ['100'], 'box too small for the inclusion test'),
         ('certify_continuous', "TM=arb('.4')", "TM=arb('1.2')", ['.5'], 'marginal rate above one'),
         ('certify_continuous', 'need(T1<th', 'need(T1>th', ['.5'], 'level condition reversed'),
         ('certify_continuous_mpmath', "self.T = I('.4')", "self.T = I('1.2')", ['.5'], 'marginal rate above one'),
         ('certify_linear_tax', '(.6,.675,0)', '(.6,.70,0)', ['1'], 'linear tax threshold too high'),
         ('certify_linear_tax', '.667 if g1 else .675)', '0. if g1 else 0.)', ['6'], 'reference point too weak to exclude negative rates'),
         ('certify_upward', "I('2.6393')", "I('1.8')", [], 'weights that are too flat'),
         ('check_two_types', 'good = d > 0', 'good = d < 0', ['1'], 'wrong sign in the two-type economies'),
         ('check_full_problem', 'TOL = 5e-3', 'TOL = 1e-9', ['1'], 'tolerance below solver accuracy'),
         ('check_identities', 'C*M0==tb-Ga', 'C*M0==tb+Ga', [], 'sign error in an identity')]
bad = 0
for prog, old, new, args, what in CASES:
    src = open(os.path.join(HERE, prog + '.py')).read()
    if src.count(old) != 1: print(f'{prog}: pattern not found ({what})'); bad = 1; continue
    src = src.replace(old, new).replace('DRAWS = 10000', 'DRAWS = 1000')
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, prog + '.py'); open(p, 'w').write(src); r = subprocess.run([sys.executable, '-I', p, *args], capture_output=True, text=True)
    good = r.returncode != 0 and 'FAILED' in r.stdout + r.stderr; bad |= not good; print(f"{prog}, {what}: {'reported as failure' if good else 'NOT DETECTED'}")
sys.exit(bad)
