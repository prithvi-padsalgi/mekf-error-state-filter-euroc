import pandas
import numpy as np

from propogation import Left_Multiplication, quat_to_Rodriguez   # quat_to_Rodriguez(qw, qv) → R, body → world
from propogation import V_still, var_t       # the two pieces V is built from
from propogation import H_Jacobian, r        # H_Jacobian(R, r) → 3x18 H, r = IMU → Leica marker, body axes (m)
from propogation import F_x, F_i, Qi, Right_Jacobian   # F_x(dt, R, RL, am, ab, Jr), F_i(Jr), Right_Jacobian(ω, dt) → Jr
from propogation import G_Jacobian           # G_Jacobian(δθ) → 18x18 reset after the attitude correction
from propogation import Q_wn, Q_an, Q_ww, Q_aw         # Qi(Q_wn, Q_an, Q_ww, Q_aw, dt), densities in that order

def leica_V(v):
    """Leica noise covariance (m^2) at velocity v, same formula as propogation.py."""
    return V_still + np.linalg.norm(v) ** 2 * var_t * np.eye(3)

def nis(y, S):
    """NIS of one reading, same formula as NIS.py. About 3 on average for a 3-axis Leica."""
    return np.dot(y.T, np.linalg.solve(S, y))

gt = pandas.read_csv('ground_truth0.csv')

start = 5984   # ground truth row where the filter starts
global_down = [0,0,-9.81]
dt = 1/200

p = gt.iloc[start:, 1:4].to_numpy()           # columns 1,2,3: px, py, pz (m, world)
t = gt.iloc[start:, 0].to_numpy() * 1e-9      # column 0: timestamps, ns → s
q = gt.iloc[start:, 4:8].to_numpy()           # columns 4,5,6,7: qw, qx, qy, qz (body → world)
v = gt.iloc[start:, 8:11].to_numpy()          # columns 8,9,10: vx, vy, vz (m/s, world)

t = t - t[0]
accel_list = []
for i in range(len(v) - 1):
    a = (v[i+1] - v[i])/(dt)
    R = quat_to_Rodriguez(q[i, 0], q[i, 1:4])
    ideal_acceleration = R.T @ (a - global_down)
    accel_list.append(ideal_acceleration)

gyro_list = []
for i in range(len(v) - 1):
    q_inv = q[i] * [1, -1, -1, -1]                        # conjugate, undoes q[i]
    dq = Left_Multiplication(q_inv) @ q[i+1]              # small rotation from q[i] to q[i+1]
    if dq[0] < 0:                                         # q and -q are the same rotation, keep the short way
        dq = -dq
    norm = np.linalg.norm(dq[1:4])
    theta = 2 * np.arctan2(norm, dq[0])
    axis = dq[1:4]/norm if norm != 0 else np.zeros(3)     # no rotation, no axis

    gyro_list.append(axis * theta/dt)


# EuRoC IMU datasheet noise densities (sensor.yaml)
gyro_density  = 1.6968e-4   # rad/s/√Hz
accel_density = 2.0e-3      # m/s²/√Hz

# noise on one reading: density * sqrt(sample rate)
sigma_gyro  = gyro_density  / np.sqrt(dt)   # ≈ 0.0024 rad/s
sigma_accel = accel_density / np.sqrt(dt)   # ≈ 0.028 m/s²

rng = np.random.default_rng()               # new random noise every run
accel_perfect = np.array(accel_list)
gyro_perfect  = np.array(gyro_list)

# true path: step the true v and perfect accelerations forward the same way the filter does
p_true = np.zeros((len(v), 3))
p_true[0] = p[0]

for i in range(len(v) - 1):
    a = (v[i+1] - v[i])/dt
    p_true[i+1] = p_true[i] + v[i] * dt + 0.5 * a * dt ** 2

# fake Leica: random gaps between readings, no marker offset yet
gap_mean  = 10      # IMU rows (10 rows = 0.05 s, about 20 Hz)
gap_sigma = 10      # IMU rows

# bias random walk (sensor.yaml): each step the bias moves by a small random amount, and the moves add up
gyro_walk_density  = 1.9393e-5   # rad/s²/√Hz
accel_walk_density = 3.0e-3      # m/s³/√Hz

sigma_gyro_walk  = gyro_walk_density  * np.sqrt(dt)   # one step, rad/s
sigma_accel_walk = accel_walk_density * np.sqrt(dt)   # one step, m/s²


simulations = []

for run in range(50):
    # new noise, biases and Leica readings for this run
    accel_noisy = accel_perfect + rng.normal(0, sigma_accel, size=accel_perfect.shape)
    gyro_noisy  = gyro_perfect  + rng.normal(0, sigma_gyro,  size=gyro_perfect.shape)

    gyro_bias_true  = np.cumsum(rng.normal(0, sigma_gyro_walk,  size=gyro_perfect.shape), axis=0)    # keep for NEES
    accel_bias_true = np.cumsum(rng.normal(0, sigma_accel_walk, size=accel_perfect.shape), axis=0)

    accel_noisy = accel_noisy + accel_bias_true
    gyro_noisy  = gyro_noisy  + gyro_bias_true

    gaps = np.round(rng.normal(gap_mean, gap_sigma, size=len(v))).astype(int)
    gaps = np.maximum(gaps, 1)                  # a gap is at least 1 row, time can't go backwards
    sensor_rows = np.cumsum(gaps)               # add up the gaps to get the row of each reading
    sensor_rows = sensor_rows[sensor_rows < len(v)]     # sensor[j] was taken at row sensor_rows[j]
    sensor = np.zeros((len(sensor_rows), 3))
    for j, k in enumerate(sensor_rows):
        sigma_leica = np.sqrt(np.diag(leica_V(v[k])))       # V's diagonal (m²) → one sigma per axis (m)
        sensor[j] = p_true[k] + rng.normal(0, sigma_leica)

    # the filter starts over
    p_est = gt.iloc[start, 1:4].to_numpy(dtype=float)  # columns 1,2,3: px, py, pz (m, world)
    v_est = v[0]
    q_est = q[0]  # initialize the heading
    surprise_list = []
    S_list = []
    bias_w = np.zeros(3)
    bias_a = np.zeros(3)
    P = np.zeros((18, 18))                      # start exactly on the truth, so no uncertainty yet
    Q = Qi(Q_wn, Q_an, Q_ww, Q_aw, dt)          # same every step
    q_error = []
    v_error = []
    H = np.zeros((3, 18))
    H[:, 0:3] = np.eye(3)

    j = 0

    for i in range(len(t) - 1):
        R = quat_to_Rodriguez(q_est[0], q_est[1:4])           # attitude before the turn, same as accel_list
        a = R @ (accel_noisy[i] - bias_a) + global_down
        p_est = p_est + v_est * dt + 0.5 * a * dt ** 2
        v_est = v_est + a * dt
        δθ = (gyro_noisy[i] - bias_w) * dt                    # rad/s → rad
        qL = np.array([1, δθ[0]/2, δθ[1]/2, δθ[2]/2])
        qL = qL / np.linalg.norm(qL)
        RL = quat_to_Rodriguez(qL[0], qL[1:4])                # the small turn as a matrix
        Jr = Right_Jacobian(gyro_noisy[i] - bias_w, dt)
        Fx = F_x(dt, R, RL, accel_noisy[i], bias_a, Jr)       # R is from before the turn
        Fi = F_i(Jr)
        P = Fx @ P @ Fx.T + Fi @ Q @ Fi.T
        q_est = Left_Multiplication(q_est) @ qL
        q_est = q_est / np.linalg.norm(q_est)
        if j < len(sensor_rows) and sensor_rows[j] == i + 1:  # everything is at row i + 1 by now
            ab = bias_a
            ωb = bias_w
            V = leica_V(v_est)
            y = sensor[j] - p_est
            S = H @ P @ H.T + V
            surprise_list.append(y)
            S_list.append(S)
            K = np.linalg.solve(S, H @ P).T
            δx = K @ y
            P = G_Jacobian(δx[6:9]) @ ((np.eye(18) - K @ H) @ P @ (np.eye(18) - K @ H).T + K @ V @ K.T) @ G_Jacobian(δx[6:9]).T
            p_est += δx[0:3]
            v_est += δx[3:6]
            bias_a = ab + δx[9:12]
            bias_w = ωb + δx[12:15]
            q_est = Left_Multiplication(q_est) @ np.array([1, δx[6] / 2, δx[7] / 2, δx[8] / 2])
            q_est = q_est / np.linalg.norm(q_est)
            j += 1
        q_error.append(np.abs(q_est - q[i+1]).max())
        v_error.append(np.abs(v_est - v[i+1]).max())

    nis_list = []
    for y, S in zip(surprise_list, S_list):
        nis_list.append(nis(y, S))
    simulations.append(np.mean(nis_list))       # one mean NIS per run
    print("run", run + 1, "mean NIS:", simulations[-1])

print("biggest q error:", max(q_error))
print("biggest v error (m/s):", max(v_error))
print(simulations)
print("average NIS over all runs:", np.mean(simulations))

