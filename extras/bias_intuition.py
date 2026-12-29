import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the main folder, where the data files are
import pandas
import numpy as np

data = pandas.read_csv('data.csv')
print(data.head())                      # first 5 rows, all columns

t = data.iloc[:, 0].to_numpy() * 1e-9   # column 0: timestamps, ns → s
omega_m = data.iloc[:, 1:4].to_numpy()  # columns 1,2,3: gyro x, y, z (rad/s)

t = t - t[0]
t = np.round(t,3)

print(omega_m.shape)                    # (36820, 3)
print(omega_m[0:5])                     # first 5 gyro rows
print(omega_m[:, 2])                    # every z-axis reading
print(t[0:5])

omega_list = omega_m.tolist()

w_mx = omega_m[:, 0]   # all x readings
w_my = omega_m[:, 1]   # all y readings
w_mz = omega_m[:, 2]   # all z readings

w_txi = 0
w_tyi = 0
w_tzi = 0

mean_w_nx = 0
mean_w_ny = 0
mean_w_nz = 0

w_bx = 0
w_by = 0
w_bz = 0

# Our Interval:
# w_bt(0) ~ 22 sec
# w_bt(T) ~ 31 sec

N = 0

for i in range(22*200, 31*200):
    w_bx = w_mx[i] + w_bx
    w_by = w_my[i] + w_by
    w_bz = w_mz[i] + w_bz

    N = N + 1

w_bx = w_bx/N
w_by = w_by/N
w_bz = w_bz/N

N = 0

for i in range(22*200, 31*200):
    mean_w_nx = (w_mx[i] - w_bx) + mean_w_nx
    mean_w_ny = (w_my[i] - w_by) + mean_w_ny
    mean_w_nz = (w_mz[i] - w_bz) + mean_w_nz

    N = N + 1

mean_w_nx = mean_w_nx/N
mean_w_ny = mean_w_ny/N
mean_w_nz = mean_w_nz/N

print([mean_w_nx,mean_w_ny,mean_w_nz])
print([w_bx,w_by,w_bz])