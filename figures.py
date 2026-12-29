"""Makes the figures in the README. Needs matplotlib.  Run: python figures.py"""
import numpy as np
import matplotlib.pyplot as plt

import offset as off          # runs the filter once and the Leica clock calibration

mekf = off.mekf
BLUE, ORANGE, INK, GREY, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': GREY, 'axes.titlecolor': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.grid': True, 'grid.color': GRID,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlelocation': 'left',
                     'axes.titlesize': 12, 'axes.axisbelow': True, 'savefig.dpi': 170})

# 1. Leica clock delay: RMS miss for every shift tried in offset.py
rms_mm = np.array(off.spread) * 1000
fig, ax = plt.subplots(figsize=(7.5, 3.8), layout='constrained')
ax.plot(off.shifts * 1000, rms_mm, color=BLUE, lw=2)
k = np.argmin(rms_mm)
ax.plot(off.shifts[k] * 1000, rms_mm[k], 'o', color=BLUE, ms=9, mec='white', mew=2)
ax.annotate(f'{off.shifts[k] * 1000:.0f} ms', (off.shifts[k] * 1000, rms_mm[k]), (0, 14),
            textcoords='offset points', ha='center', color=INK, weight='bold')
ax.set(xlabel='Time subtracted from the Leica timestamps (ms)', ylabel='RMS miss per axis (mm)', ylim=(0, None), xlim=(0, 300),
       title='The Leica path lines up with ground truth at one shift')
fig.savefig('docs/leica-delay.png')

# 2. How far each Leica reading misses, against speed
t_rms = np.sqrt(off.var_t)
fig, ax = plt.subplots(figsize=(7.5, 4.2), layout='constrained')
ax.scatter(off.norm_v, off.norm_diff * 1000, s=9, color=BLUE, alpha=0.3, lw=0, label='One Leica reading')
v_line = np.array([0, off.norm_v.max()])
ax.plot(v_line, t_rms * v_line * 1000, color=ORANGE, lw=2, label=f'speed × {t_rms * 1000:.1f} ms')
ax.set(xlabel='Drone speed (m/s)', ylabel='Distance from ground truth (mm)', ylim=(0, None), xlim=(0, None),
       title='The faster the drone flies, the further off the Leica reading is')
ax.legend(frameon=False, loc='upper left', labelcolor=INK)
fig.savefig('docs/miss-vs-speed.png')

# 3. Predicted prism path against ground truth, just before each Leica update
y = np.array(mekf.surprise_list)
used = slice(mekf.j - len(y), mekf.j)
t_used, pred = mekf.t_leica0[used], mekf.pos_leica[used] - y
fly = (t_used >= off.t_gt[0]) & (t_used <= off.t_gt[-1])
t_used, pred, y = t_used[fly], pred[fly], y[fly]
true = np.column_stack([np.interp(t_used, off.t_gt, off.true_leica[:, a]) for a in range(3)])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.3), layout='constrained', width_ratios=[1, 1.25])
a1.plot(true[:, 0], true[:, 1], color=ORANGE, lw=4, alpha=0.55, label='Ground truth')
a1.plot(pred[:, 0], pred[:, 1], color=BLUE, lw=1.2, label='Filter')
a1.set_aspect('equal', adjustable='datalim')
a1.set(xlabel='x (m)', ylabel='y (m)', title='Path from above')
a1.legend(frameon=False, labelcolor=INK)
a2.plot(t_used, np.linalg.norm(pred - true, axis=1) * 100, color=BLUE, lw=1)
a2.set(xlabel='Time (s)', ylabel='Distance from ground truth (cm)', ylim=(0, None), title='Prism position error before each Leica update')
fig.savefig('docs/path-vs-truth.png')

# 4. NIS at every update
nis = np.array([a @ np.linalg.solve(S, a) for a, S in zip(y, np.array(mekf.S_list)[fly])])
fig, ax = plt.subplots(figsize=(7.5, 4.0), layout='constrained')
ax.scatter(t_used, nis, s=9, color=BLUE, alpha=0.4, lw=0)
ax.set_yscale('log')
for level, text in ((3, 'expected mean, 3'), (7.815, '95% limit, 7.81')):
    ax.axhline(level, color=INK, lw=1.2, ls='--' if level > 3 else '-')
    ax.annotate(text, (1.01, level), xycoords=('axes fraction', 'data'), va='center', color=INK, annotation_clip=False)
ax.set(xlabel='Time (s)', ylabel='NIS (log scale)', ylim=(1e-2, None), title='NIS at each Leica update, final run')
fig.savefig('docs/nis-over-time.png')

print(f'median prism error {np.median(np.linalg.norm(pred - true, axis=1)) * 100:.2f} cm, '
      f'above the 95% limit: {np.mean(nis > 7.815) * 100:.0f}% of in-flight updates')
