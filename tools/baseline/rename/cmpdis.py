# cmpdis.py <ren_dir> <base_dev> <new_dev> <k>: prove commit k is rename-only. For every object:
# (1) __cstring bytes identical, (2) demangled disassembly identical after applying modules 1..k's renames to the base,
# (3) demangled nm symbols identical after the same renames.
import json, os, re, subprocess, sys
R, A, B, K = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
MODULES = [{'PLINK','BGEN','VCF','genotype_index'}, {'SKAT_funcs','SPA_binary','SPA_survival','SPA','CCT','ER_binary_func','approxfun'},
           {'GENO_null','getMem'}, {'UTIL'}, {'Main','LDmat','SAIGE_test','test'}]
live = set().union(*MODULES[:K])
skip = {'local variable', 'parameter', 'member', 'macro definition'}
mp = {}
for e in json.load(open(R + '/names.json')):
    if e['kind'] in skip or os.path.splitext(e['file'])[0] not in live: continue
    if mp.setdefault(e['old'], e['new']) != e['new']: sys.exit(f'ambiguous {e["old"]}')
rx = re.compile(r'\b(' + '|'.join(sorted(map(re.escape, mp), key=len, reverse=True)) + r')\b') if mp else None
def run(*c): return subprocess.run(c, capture_output=True, check=True).stdout
def dem(b): return subprocess.run(['c++filt'], input=b, capture_output=True, check=True).stdout.decode('latin-1')
exports = set(open(R + '/exports.txt').read().split())
def sub(m):   # an exported free function sharing a renamed method's name keeps its name unless qualified
    n = m.group(1)
    if n in exports and m.string[max(0, m.start() - 2):m.start()] != '::': return n
    return mp[n]
def ren(t): return rx.sub(sub, t) if rx else t
mangled = {f'{len(o)}{o}'.encode(): f'{len(n)}{n}'.encode() for o, n in mp.items()}
mrx = re.compile(rb'(?<![0-9])(' + b'|'.join(sorted(map(re.escape, mangled), key=len, reverse=True)) + rb')') if mangled else None   # length prefix bounds the name
def ren_cstr(b): return mrx.sub(lambda m: mangled[m.group(1)], b) if mrx else b
def unprefix(t): return '\n'.join(l[1:] if l.startswith('_') and not l.startswith('__Z') else l for l in t.split('\n'))
bad = 0
for o in sorted(f for f in os.listdir(A + '/app/src') if f.endswith('.o')):
    a, b = f'{A}/app/src/{o}', f'{B}/app/src/{o}'
    if not os.path.exists(b): print(o, 'only in base'); continue
    sec = lambda p: subprocess.run(['segedit', p, '-extract', '__TEXT', '__cstring', '/dev/stdout'], capture_output=True).stdout
    ca_raw, cb_raw = sec(a), sec(b)
    da = ren(dem(run('otool', '-tv', a)).split('\n', 1)[1]); db = dem(run('otool', '-tv', b)).split('\n', 1)[1]
    na = sorted(ren(unprefix(dem(run('nm', '-j', a)))).split('\n')); nb = sorted(unprefix(dem(run('nm', '-j', b))).split('\n'))
    probs = [n for n, ok in (('cstring', ren_cstr(ca_raw) == cb_raw), ('disasm', da == db), ('symbols', na == nb)) if not ok]
    if probs:
        bad += 1; print(o, 'DIFFERS:', probs)
        if 'disasm' in probs:
            la, lb = da.split('\n'), db.split('\n')
            for i, (x, y) in enumerate(zip(la, lb)):
                if x != y: print('  first diff line', i, '\n  base:', x[:200], '\n  new: ', y[:200]); break
print(f'commit {K}: {bad} objects differ (renames applied: {len(mp)})')
