import pandas
import numpy as np
from scipy.linalg import block_diag


data = pandas.read_csv('data.csv')
verification_data = pandas.read_csv('leica0.csv')
gt = pandas.read_csv('ground_truth0.csv')

def skew_3d(v):
    """Converts a 3D vector into a 3x3 skew-symmetric matrix."""
    x, y, z = v
    return np.array([
        [ 0, -z,  y],
        [ z,  0, -x],
        [-y,  x,  0]
    ])

def Left_Multiplication(q):
    c, x, y, z = q
    return np.array([
        [c , -x , -y, -z],
        [x , c , -z , y],
        [y , z , c , -x],
        [z , -y , x , c]
    ])

def Right_Multiplication(p):
    c, x, y, z = p
    return np.array([
        [c, -x, -y, -z],
        [x, c, z, -y],
        [y, -z, c, x],
        [z, y, -x, c]
    ])

def F_x (dt, RGL, RL, am, ab, Jr):
    return np.block([
        [np.eye(3) , np.eye(3) * dt , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3))],
        [np.zeros((3, 3)) , np.eye(3) , -RGL @ skew_3d(am - ab) * dt , -RGL * dt , np.zeros((3, 3)) , np.eye(3) * dt],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , RL.T , np.zeros((3, 3)) , -Jr * dt , np.zeros((3, 3))],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.eye(3) , np.zeros((3, 3)) , np.zeros((3, 3))],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.eye(3) , np.zeros((3, 3))],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.eye(3)]
    ])

def F_i(Jr):
    return np.block([
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3))],
        [np.eye(3) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3))],
        [np.zeros((3, 3)) , Jr , np.zeros((3, 3)) , np.zeros((3, 3))],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.eye(3) , np.zeros((3, 3))],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.eye(3)],
        [np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3)) , np.zeros((3, 3))]
    ])

def Qi(Q_wn, Q_an, Q_ww, Q_aw,dt):
    return np.block([
        [np.eye(3) * Q_an**2 *dt, np.zeros((3,3)), np.zeros((3,3)), np.zeros((3,3))],
        [np.zeros((3,3)), np.eye(3) * Q_wn**2 *dt, np.zeros((3,3)), np.zeros((3,3))],
        [np.zeros((3,3)), np.zeros((3,3)), np.eye(3) * Q_aw**2 *dt, np.zeros((3,3))],
        [np.zeros((3,3)), np.zeros((3,3)), np.zeros((3,3)), np.eye(3) * Q_ww**2 *dt]
    ])

def quat_to_Rodriguez(qw,qv):
    return (qw**2 - np.linalg.norm(qv)**2) * np.eye(3) + 2 * qw * skew_3d(qv) + 2 * np.outer((qv),(qv).T)

def Right_Jacobian(ω,dt):
    θ = ω*dt
    norm_θ = np.linalg.norm(θ)
    skew_θ = skew_3d(θ)
    return (np.eye(3) - ((1 - np.cos(norm_θ))/norm_θ**2) * skew_θ + ((norm_θ - np.sin(norm_θ))/(norm_θ)**3) * skew_θ @ skew_θ) if norm_θ >= 1e-6 else np.eye(3) - 0.5 * skew_θ + (1 / 6) * skew_θ @ skew_θ

def H_Jacobian(R,r):
    return np.block(
        [np.eye(3),np.zeros((3,3)),-R @ skew_3d(r),np.zeros((3,3)),np.zeros((3,3)),np.zeros((3,3))]
    )

def G_Jacobian(δθ):
    return block_diag(
    np.eye(3), np.eye(3), np.eye(3) - 0.5 * skew_3d(δθ), np.eye(3), np.eye(3), np.eye(3)
    )

t_leica0 = (verification_data.iloc[:, 0].to_numpy() - data.iloc[0, 0]) * 1e-9 - 0.135
pos_leica = verification_data.iloc[:, 1:4].to_numpy()

keep = t_leica0 >= 0          # True/False for every sample
t_leica0, pos_leica = t_leica0[keep], pos_leica[keep]
CAL_leica0 = (t_leica0 >= 22) & (t_leica0 <= 31)

x_var_leica0 = np.var(pos_leica[CAL_leica0][:, 0],axis=0,ddof=1)
y_var_leica0 = np.var(pos_leica[CAL_leica0][:, 1],axis=0,ddof=1)
z_var_leica0 = np.var(pos_leica[CAL_leica0][:, 2],axis=0,ddof=1)

# V = np.diag([x_var_leica0,y_var_leica0,z_var_leica0])   # old: drone sitting still
# var = [3.5096520012209234e-06, 2.8356745302225837e-05, 2.5405882012278177e-06]   # in flight, m^2, from offset.py
# V = np.diag(var)

V_still = np.diag([x_var_leica0, y_var_leica0, z_var_leica0])   # drone sitting still, m^2
var_t = 8.98e-5   # typical leftover Leica lateness squared, s^2, from offset.py

Q_wn = 1.6968e-04
Q_an = 2.0000e-3
Q_ww = 1.9393e-05
Q_aw = 3.0000e-3

accel_bias_repeatability = np.array([20.0e-3, 20.0e-3, 20.0e-3]) * 9.81

t = data.iloc[:, 0].to_numpy() * 1e-9   # column 0: timestamps, ns → s

omega_m = data.iloc[:, 1:4].to_numpy()  # columns 1,2,3: gyro x, y, z (rad/s)
acceleration_m = data.iloc[:, 4:7].to_numpy()   # columns 4,5,6: acc x, y, z (m/s^2)


t = t - t[0]
dt = 1/200 #roughly size of each discreet step considering 200 Hz

CAL = slice(22*200, 31*200) # calibration window, 22–31 s
N = omega_m[CAL].shape[0]   # readings in the CAL window
T_cal = N * dt              # CAL window length, s

bias_w = omega_m[CAL].mean(axis=0)
bias_a = np.zeros(3)

σ_wn = np.maximum(Q_wn / np.sqrt(dt), (np.sqrt((omega_m[CAL]).var(axis=0, ddof=1) - Q_ww**2 * T_cal))) # comparing given values of gyro/accelerometer vs. measured std from the calibration window
σ_an = np.maximum(Q_an / np.sqrt(dt), (np.sqrt((acceleration_m[CAL]).var(axis=0, ddof=1) - Q_aw**2 * T_cal)))

local_down = acceleration_m[CAL].mean(axis=0)
local_z = local_down/np.linalg.norm(local_down)
global_down = [0,0,-9.81]
global_z = [0,0,1]

r = np.array([0.0748903, -0.0184772, -0.120209])   # IMU → Leica marker, body axes (m)

M = (np.eye(3) - np.outer(local_z, local_z.T)) # extracts the perpendicular component of a vector with respect to local_down
S_tilt = np.diag(np.sqrt((accel_bias_repeatability**2 + Q_aw**2 * T_cal)/9.80665**2)) # small angle approximation of arctan ~ theta
σ_ψ = np.deg2rad(1.0)

var_δθ = (M @ S_tilt) @ (M @ S_tilt).T + σ_ψ**2 * np.outer(local_z, local_z)
var_δv = np.zeros((3,3))
var_δp = np.zeros((3,3))
var_δab = np.diag(accel_bias_repeatability**2)
var_δωb = np.diag(σ_wn**2 / N)
var_δg = np.zeros((3,3))

P = block_diag(var_δp, var_δv, var_δθ, var_δab, var_δωb, var_δg)

b_heading_x = M @ [0,1,0]
b_heading_x = b_heading_x / np.linalg.norm(b_heading_x)

cos_theta = np.dot(global_z, local_z)
angle_rad = np.arccos(np.clip(cos_theta, -1.0, 1.0))

n = np.cross(local_z, global_z)
n = n / np.linalg.norm(n)

nx = skew_3d(n)

q_true = gt.iloc[5984, 4:8].to_numpy(dtype=float)
R = np.eye(3) + np.sin(angle_rad) * nx + (1 - np.cos(angle_rad)) * nx @ nx
R_true = quat_to_Rodriguez(q_true[0], q_true[1:4])
global_heading_x = R @ b_heading_x
global_heading_x_true = R_true @ b_heading_x
cos_theta_heading = np.dot(global_heading_x, global_heading_x_true)
angle_rad_heading = np.arccos(np.clip(cos_theta_heading, -1.0, 1.0))

n_heading = np.cross(global_heading_x, global_heading_x_true)
n_heading = n_heading / np.linalg.norm(n_heading)

nx_heading = skew_3d(n_heading)
R_heading = np.eye(3) + np.sin(angle_rad_heading) * nx_heading + (1 - np.cos(angle_rad_heading)) * nx_heading @ nx_heading
R = R_heading @ R

qGL = np.array([np.cos(angle_rad/2), n[0] * np.sin(angle_rad/2), n[1] * np.sin(angle_rad/2), n[2] * np.sin(angle_rad/2)])
q_heading = np.array([np.cos(angle_rad_heading/2), n_heading[0] * np.sin(angle_rad_heading/2), n_heading[1] * np.sin(angle_rad_heading/2), n_heading[2] * np.sin(angle_rad_heading/2)])
qGL = Left_Multiplication(q_heading) @ qGL

i = 0
j = np.searchsorted(t_leica0, t[CAL.stop])

p = pos_leica[CAL_leica0].mean(axis=0) - R @ r
v = np.array([0,0,0])

surprise_list = []
S_list = []

for i in range(CAL.stop, len(omega_m) - 1):
        ab = bias_a
        ωb = bias_w
        ω_old = omega_m[i] - bias_w
        am = acceleration_m[i]
        a = R @ (am - ab) + global_down
        p = p + v * dt + 0.5 * a * dt ** 2
        v = v + a * dt
        while t[i+1] >= t_leica0[j] >= t[i]:
            H = H_Jacobian(R, r)
            ab = bias_a
            ωb = bias_w
            y = pos_leica[j] - (p + R @ r)
            V = V_still + np.linalg.norm(v) ** 2 * var_t * np.eye(3)  # grows with speed
            S = H @ P @ H.T + V
            surprise_list.append(y)
            S_list.append(S)
            K = np.linalg.solve(S, H @ P).T   # same as P @ H.T @ inv(S)
            δx = K @ y
            P = G_Jacobian(δx[6:9]) @ ((np.eye(18) - K @ H) @ P @ (np.eye(18) - K @ H).T + K @ V @ K.T) @ G_Jacobian(δx[6:9]).T # Joseph x G
            p = p + δx[0:3]
            v = v + δx[3:6]
            bias_a = ab + δx[9:12]
            bias_w = ωb + δx[12:15]
            qGL = Left_Multiplication(qGL) @ np.array([1, δx[6]/2, δx[7]/2, δx[8]/2])
            qGL = qGL / np.linalg.norm(qGL)
            j += 1
        i += 1
        ω_next = omega_m[i] - bias_w
        ω_mid = (ω_old + ω_next) / 2
        u_mid = ω_mid/np.linalg.norm(ω_mid) if np.linalg.norm(ω_mid) != 0 else np.zeros_like(ω_mid)
        Jr = Right_Jacobian(ω_mid,dt)
        ω_mid = np.linalg.norm(ω_mid)
        q_change_0 = np.array([np.cos(ω_mid*dt/2),u_mid[0] * np.sin(ω_mid*dt/2), u_mid[1] * np.sin(ω_mid*dt/2), u_mid[2] * np.sin(ω_mid*dt/2)])
        colinear_change = np.cross(ω_old, ω_next)
        q_change_1 = (dt**2 / 24) * np.array([0, colinear_change[0], colinear_change[1], colinear_change[2]])
        qL = (q_change_0 + q_change_1)
        qGL =  Left_Multiplication(qGL) @ qL
        qL = qL / np.linalg.norm(qL) if np.linalg.norm(qL) != 0 else np.zeros_like(qL)
        qGL = qGL / np.linalg.norm(qGL) if np.linalg.norm(qGL) != 0 else np.zeros_like(qGL)

        qw_GL = qGL[0]
        qv_GL = qGL[1:4]
        qw_L = qL[0]
        qv_L = qL[1:4]

        R = quat_to_Rodriguez(qw_GL,qv_GL)
        RL = quat_to_Rodriguez(qw_L, qv_L)

        Fx = F_x(dt, R, RL, am, ab, Jr)
        Fi = F_i(Jr)

        P = Fx @ P @ Fx.T + Fi @ Qi(Q_wn, Q_an, Q_ww, Q_aw,dt) @ Fi.T