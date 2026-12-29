import numpy as np

import propogation as mekf   # runs the whole filter once, then use mekf.<variable>

t0 = mekf.data.iloc[0, 0]   # first IMU timestamp, ns

# Leica: raw times, 0.135 NOT subtracted
t_leica = (mekf.verification_data.iloc[:, 0].to_numpy() - t0) * 1e-9   # s
fly = (t_leica >= 46) & (t_leica <= 180)
pos_leica = mekf.verification_data.iloc[:, 1:4].to_numpy()             # m
pos_leica = pos_leica[fly]
t_leica = t_leica[fly]

# ground truth
t_gt = (mekf.gt.iloc[:, 0].to_numpy() - t0) * 1e-9       # s
fly_true = (t_gt >= 45) & (t_gt <= 181)
p_true = mekf.gt.iloc[:, 1:4].to_numpy(dtype=float)      # m
q_true = mekf.gt.iloc[:, 4:8].to_numpy(dtype=float)      # qw, qx, qy, qz
v_true = mekf.gt.iloc[:, 8:11].to_numpy(dtype=float)     # m/s
p_true = p_true[fly_true]
q_true = q_true[fly_true]
v_true = v_true[fly_true]
t_gt = t_gt[fly_true]
r = mekf.r   # IMU → prism, body axes (m)

true_leica = []

for j in range(len(t_gt)):
    R_true = mekf.quat_to_Rodriguez(q_true[j][0], q_true[j][1:4])
    true_leica.append(p_true[j] + R_true @ r)

true_leica = np.array(true_leica)

shifts = np.arange(0, 0.3, 0.001)
spread = []


for shift in shifts:
    x = np.interp(t_leica - shift, t_gt, true_leica[:, 0])
    y = np.interp(t_leica - shift, t_gt, true_leica[:, 1])
    z = np.interp(t_leica - shift, t_gt, true_leica[:, 2])
    diff = pos_leica - np.column_stack([x, y, z])
    spread.append(np.sqrt(np.mean(diff**2)))

offset = shifts[np.argmin(spread)]

x = pos_leica[:, 0] - np.interp(t_leica - offset, t_gt, true_leica[:, 0])
y = pos_leica[:, 1] - np.interp(t_leica - offset, t_gt, true_leica[:, 1])
z = pos_leica[:, 2] - np.interp(t_leica - offset, t_gt, true_leica[:, 2])
norm_diff = (np.linalg.norm([x,y,z], axis=0))
norm_v = np.interp(t_leica - offset, t_gt, np.linalg.norm(v_true, axis=1))

var_t = np.mean((norm_diff / norm_v)**2)
print(var_t)






#var_x = np.var(pos_leica[:, 0] - np.interp(t_leica - offset, t_gt, true_leica[:, 0]))
#var_y = np.var(pos_leica[:, 1] - np.interp(t_leica - offset, t_gt, true_leica[:, 1]))
#var_z = np.var(pos_leica[:, 2] - np.interp(t_leica - offset, t_gt, true_leica[:, 2]))
#var = [var_x, var_y, var_z]

# 3. try many shifts, keep the smallest gap

