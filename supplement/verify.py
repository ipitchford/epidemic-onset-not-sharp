"""Rerun computational evidence in a disposable directory.
No network calls. Assertions must remain enabled.
"""
from pathlib import Path
import argparse,hashlib,subprocess,shutil,sys,tempfile
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--diaries',type=Path,help='Goeyvaerts.rda at pinned revision')
p.add_argument('--original',nargs=2,type=Path,metavar=('RDS','CSV'),help='Pinned compiled_pub_els.rds and combined_empirical_diff_fs.csv')
a=p.parse_args()
src=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Leave Python assertions enabled.')
def same(file,actual):
    expected=(src/file).read_bytes()
    if file.endswith('.txt'):
        expected=expected.replace(b'\r\n',b'\n')
        actual=actual.replace(b'\r\n',b'\n')
    if expected!=actual:raise ValueError('Outputs differ: '+file)
def run(script,*args,log=None,files=()):
    r=subprocess.run([sys.executable,'-B',script+'.py',*args],cwd=wd,stdout=subprocess.PIPE,check=True)
    same(log or (script+'.txt'),r.stdout)
    for name in files:same(name,(wd/name).read_bytes())
    print('PASS',script,flush=True)
with tempfile.TemporaryDirectory() as td:
    wd=Path(td)
    for f in src.glob('*.py'):shutil.copy(f,wd)
    if a.diaries:
        r=subprocess.run([sys.executable,'-B','extract.py',a.diaries.resolve()],cwd=wd,capture_output=True,check=True)
        same('graphs.csv',r.stdout);same('survey_check.txt',r.stderr)
        (wd/'graphs.csv').write_bytes(r.stdout)
        print('PASS original household source',flush=True)
    else:shutil.copy(src/'graphs.csv',wd)
    for s in ['diamond','verify_connector','values']:run(s)
    run('households',log='household_results.txt',files=['asymmetry.csv'])
    run('all_rates',files=['all_rates.csv'])
    for s in ['rate_maxima','sensitivity']:run(s)
    run('moment_check',files=['moment_comparison.csv'])
    run('profile_grid',files=['profile_grid.csv','grid_test.csv'])
    structure=['topology_counts.csv','corpus.csv']
    if a.original:
        raw=[v.resolve() for v in a.original]
        run('corpus',*raw,files=structure)
        run('paths',*raw,files=['network89_polynomial.csv','network89.csv'])
    else:
        for name in structure+['network89_polynomial.csv']:shutil.copy(src/name,wd)
        run('paths',log='paths_exact.txt',files=['network89_exact.csv'])
    run('network_test','--selftest')
    print('All requested calculations match. Raw diary input:',bool(a.diaries),'Raw study inputs:',bool(a.original))

