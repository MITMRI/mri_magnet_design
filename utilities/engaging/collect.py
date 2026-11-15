"""
Summarize the 72 mT sweep (utilities/engaging/sweep.sh): one row per task from <tag>.json and <tag>_tol.txt.

    python utilities/engaging/collect.py results/12cm/final
"""

import glob
import json
import os
import re
import sys

d = sys.argv[1] if len(sys.argv) > 1 else 'results/12cm/final'
rows = []
for f in sorted(glob.glob(os.path.join(d, 'L*_s*.json'))):
    if '_stage_' in f:
        continue
    tag = os.path.basename(f)[:-5]
    js = json.load(open(f))
    med = p90 = None
    tol = os.path.join(d, tag + '_tol.txt')
    if os.path.exists(tol):
        for line in open(tol):
            if line.startswith('all: pos') and 'deg, 3%' in line:
                v = re.findall(r'[\d.]+', line.split('%', 1)[1])
                med, p90 = float(v[0]), float(v[2])
    st = js.get('milp_stages', {})
    gap = {k: 100 * (v['value'] - v['bound']) / max(abs(v['value']), 1e-9) for k, v in st.items()}
    rows.append((tag, js['magnets'], js['B0_mT'], js['ppm_120mm_sphere'], js['asbuilt_rms_ppm'], med, p90,
                 js['magnet_length_mm'], js['bore_id_mm'], js['od_mm'], gap.get('count'), st.get('count', {}).get('bound')))

print(f'{"tag":12s} {"magnets":>7s} {"B0 mT":>6s} {"ppm":>5s} {"rms":>5s} {"MC med":>7s} {"MC p90":>7s} '
      f'{"length":>6s} {"ID":>6s} {"OD":>6s}  count gap / bound')
for r in sorted(rows, key=lambda r: (r[1], r[4])):
    f = lambda x, w, p=0: f'{x:{w}.{p}f}' if x is not None else ' ' * (w - 1) + '-'
    print(f'{r[0]:12s} {r[1]:7d} {r[2]:6.2f} {r[3]:5.1f} {r[4]:5.0f} {f(r[5], 7)} {f(r[6], 7)} {r[7]:6.1f} '
          f'{r[8]:6.1f} {r[9]:6.1f}  {f(r[10], 5, 2)}% / {f(r[11], 6, 1)}')
