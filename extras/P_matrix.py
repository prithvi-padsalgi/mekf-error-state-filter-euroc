import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the main folder, where the data files are
import pandas
import numpy as np

data = pandas.read_csv('data.csv')

t = data.iloc[:, 0].to_numpy() * 1e-9   # column 0: timestamps, ns → s
omega_m = data.iloc[:, 1:4].to_numpy()  # columns 1,2,3: gyro x, y, z (rad/s)
acceleration_m = data.iloc[:, 4:7].to_numpy()   # columns 4,5,6: acc x, y, z (m/s^2)

t = t - t[0]
t = np.round(t,3)

omega_list = omega_m.tolist()

w_mx = omega_m[:, 0]   # all x readings
w_my = omega_m[:, 1]   # all y readings
w_mz = omega_m[:, 2]   # all z readings

a_mx = acceleration_m[:, 0]   # all x readings
a_my = acceleration_m[:, 1]   # all y readings
a_mz = acceleration_m[:, 2]   # all z readings

w_txi = 0
w_tyi = 0
w_tzi = 0

w_bx = 0
w_by = 0
w_bz = 0

a_txi = 0
a_tyi = 0
a_tzi = 0

a_bx = 0
a_by = 0
a_bz = 0

w_avgx = 0
a_avgx = 0

w_avgy = 0
a_avgy = 0

w_avgz = 0
a_avgz = 0

# Our Interval:
# w_bt(0) ~ 22 sec
# w_bt(T) ~ 31 sec

N = 0

for i in range(22*200, 31*200):
    w_bx += w_mx[i]
    w_by += w_my[i]
    w_bz += w_mz[i]

    w_avgx += w_mx[i]
    w_avgy += w_my[i]
    w_avgz += w_mz[i]

    N = N + 1

for i in range(22*200, 31*200):
    a_bx += a_mx[i]
    a_by += a_my[i]
    a_bz += a_mz[i]

    a_avgx += a_mx[i]
    a_avgy += a_my[i]
    a_avgz += a_mz[i]

w_bx = w_bx/N
w_by = w_by/N
w_bz = w_bz/N

w_avgx = w_avgx/N
w_avgy = w_avgy/N
w_avgz = w_avgz/N

a_bx = a_bx/N
a_by = a_by/N
a_bz = a_bz/N

a_avgx = a_avgx/N
a_avgy = a_avgy/N
a_avgz = a_avgz/N

print([w_bx,w_by,w_bz])
print([a_bx,a_by,a_bz])
print([w_avgx,w_avgy,w_avgz])
print([a_avgx,a_avgy,a_avgz])

Q_wn = 1.6968*10**-4
Q_an = 2.0*10**-3
Q_ww = 1.9393*10**-5
Q_aw = 3.0*10**-3

Qi = np.array([[Q_an, 0, 0, 0], [0, Q_wn, 0, 0], [0, 0, Q_aw, 0], [0, 0, 0, Q_ww]])
Fi = np.zeros((6,4))