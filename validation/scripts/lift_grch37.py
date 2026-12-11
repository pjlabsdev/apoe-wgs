# lift37.py: SAM on stdin (GRCh38 chr19 region) -> SAM on GRCh37 coordinates (shift 503257,
# valid because the 7-kb APOE window is identical in both assemblies; test of the GRCh37 path only)
import sys
D = 503257
for l in sys.stdin:
    if l.startswith('@SQ'):
        if '\tSN:chr19\t' in l: print('@SQ\tSN:19\tLN:59128983')
        continue
    if l.startswith('@'): print(l, end=''); continue
    f = l.rstrip('\n').split('\t')
    if f[2] != 'chr19': continue
    f[2] = '19'; f[3] = str(int(f[3]) + D)
    if f[6] in ('=', 'chr19'): f[6] = '='; f[7] = str(int(f[7]) + D)
    else: f[6] = '*'; f[7] = '0'; f[1] = str(int(f[1]) | 8)
    f = f[:11] + [t for t in f[11:] if not t.startswith(('SA:', 'MD:', 'NM:'))]
    print('\t'.join(f))
