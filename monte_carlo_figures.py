"""Makes the figures in MONTE_CARLO.md. Needs matplotlib.  Run: python monte_carlo_figures.py  (about 5 minutes)"""
import numpy as np
import matplotlib.pyplot as plt

import NIS as real            # the real flight
import monte_carlo as mc      # runs the 50 simulated flights once

BLUE, ORANGE, INK, GREY, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': GREY, 'axes.titlecolor': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.grid': True, 'grid.color': GRID,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlelocation': 'left',
                     'axes.titlesize': 12, 'axes.axisbelow': True, 'savefig.dpi': 170})

# 1. Mean NIS of every simulated flight, next to the real one
runs, real_nis = np.array(mc.simulations), np.mean(real.NIS)
readings = len(mc.sensor_rows)                  # Leica readings in the last flight, about the same in all of them
half = 1.96 * np.sqrt(6 / readings)             # NIS has variance 6, so this holds 95% of honest flights
fig, ax = plt.subplots(figsize=(7.5, 4.0), layout='constrained')
ax.axhspan(3 - half, 3 + half, color=GRID, lw=0)
ax.plot(range(1, len(runs) + 1), runs, 'o', color=BLUE, ms=6, mec='white', mew=0.8)
ax.axhline(real_nis, color=ORANGE, lw=2)
ax.annotate(f'Real flight, {real_nis:.2f}', (1, real_nis), (0, -16), textcoords='offset points', color=INK)
ax.annotate(f'{len(runs)} simulated flights, average {runs.mean():.2f}', (1, 3 + half), (0, 10), textcoords='offset points', color=INK)
ax.set(xlabel='Simulated flight', ylabel='Mean NIS', ylim=(0, 8), xlim=(0, len(runs) + 1), title='With noise it was told about, the filter averages a NIS of 3')
fig.savefig('docs/monte-carlo-nis.png')
print(f'real flight {real_nis:.2f}, {len(runs)} runs: average {runs.mean():.3f}, from {runs.min():.2f} to {runs.max():.2f}, '
      f'{np.mean(np.abs(runs - 3) < half) * 100:.0f}% inside 3 +/- {half:.2f}')

# 2. Propagation only, no Leica: the spread of 400 flights against the sigma that P predicts
flights, rng, dt, n = 400, np.random.default_rng(0), mc.dt, len(mc.gyro_perfect)

def turn(R, θ):
    """R times the small rotation θ, for every flight at once (Rodrigues)."""
    angle = np.linalg.norm(θ, axis=1)[:, None, None] + 1e-12
    K = np.zeros((len(θ), 3, 3))
    K[:, 0, 1], K[:, 0, 2], K[:, 1, 2] = -θ[:, 2], θ[:, 1], -θ[:, 0]
    K -= K.transpose(0, 2, 1)
    K /= angle
    return R @ (np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K)

v_est = np.tile(mc.v[0], (flights, 1))
R_est = np.tile(mc.quat_to_Rodriguez(mc.q[0, 0], mc.q[0, 1:4]), (flights, 1, 1))
bias_w, bias_a = np.zeros((flights, 3)), np.zeros((flights, 3))
q_true = mc.q / np.linalg.norm(mc.q, axis=1)[:, None]     # some q in the file are slightly longer than 1, which adds up over 30,000 steps
P, Q = np.zeros((18, 18)), mc.Qi(mc.Q_wn, mc.Q_an, mc.Q_ww, mc.Q_aw, dt)
time, spread, claim = [], [], []
for i in range(n):
    am, ω = mc.accel_perfect[i], mc.gyro_perfect[i]
    bias_w += rng.normal(0, mc.sigma_gyro_walk, bias_w.shape)
    bias_a += rng.normal(0, mc.sigma_accel_walk, bias_a.shape)
    accel = am + bias_a + rng.normal(0, mc.sigma_accel, bias_a.shape)
    gyro = ω + bias_w + rng.normal(0, mc.sigma_gyro, bias_w.shape)
    v_est = v_est + (np.einsum('nij,nj->ni', R_est, accel) + mc.global_down) * dt
    R_est = turn(R_est, gyro * dt)
    R = mc.quat_to_Rodriguez(q_true[i, 0], q_true[i, 1:4])
    RL = R.T @ mc.quat_to_Rodriguez(q_true[i + 1, 0], q_true[i + 1, 1:4])
    Jr = mc.Right_Jacobian(ω, dt)
    Fx, Fi = mc.F_x(dt, R, RL, am, np.zeros(3), Jr), mc.F_i(Jr)
    P = Fx @ P @ Fx.T + Fi @ Q @ Fi.T
    if (i + 1) % 200 == 0:                      # once a second
        E = mc.quat_to_Rodriguez(q_true[i + 1, 0], q_true[i + 1, 1:4]).T @ R_est          # attitude error as a matrix
        δθ = np.stack([E[:, 2, 1] - E[:, 1, 2], E[:, 0, 2] - E[:, 2, 0], E[:, 1, 0] - E[:, 0, 1]], axis=1) / 2
        errors = np.hstack([v_est - mc.v[i + 1], np.rad2deg(δθ), bias_a, bias_w])
        time.append((i + 1) * dt)
        spread.append(np.sqrt(np.mean(errors ** 2, axis=0)))
        claim.append(np.sqrt(np.diag(P)[3:15]) * np.r_[np.ones(3), np.full(3, np.rad2deg(1)), np.ones(6)])
time, spread, claim = np.array(time), np.array(spread), np.array(claim)

fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), layout='constrained')
for ax, k, name in ((axes[0], slice(0, 3), 'Velocity error (m/s)'), (axes[1], slice(3, 6), 'Attitude error (°)')):
    ax.plot(time, np.linalg.norm(spread[:, k], axis=1), color=BLUE, lw=2, label=f'Spread of {flights} simulated flights')
    ax.plot(time, np.linalg.norm(claim[:, k], axis=1), color=ORANGE, lw=2, ls='--', label='What P predicts')
    ax.set(xlabel='Time without a Leica reading (s)', ylabel=name, ylim=(0, None), xlim=(0, None))
fig.suptitle('Without the Leica, the errors grow as fast as P says they should', x=0.01, ha='left', fontsize=12, color=INK)
axes[0].legend(frameon=False, loc='upper left', labelcolor=INK)
fig.savefig('docs/monte-carlo-drift.png')
ratio = spread[-1] / claim[-1]
print('spread / P at the end, 3 axes each:')
for name, k in (('velocity', 0), ('attitude', 3), ('accel bias', 6), ('gyro bias', 9)):
    print(f'  {name:<11}', np.round(ratio[k:k + 3], 2))
