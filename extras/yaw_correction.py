import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the main folder, where the data files are
import pandas
import numpy as np
from scipy.stats import chi2

def chi_squared_acc_xy_scatter (acc_window, σx, σy, i):
    return (len(acc_window[i]) - 1)*np.var(acc_window[i][:, :2],axis=0,ddof=1)/np.array([σx**2, σy**2])
def chi_squared_acc_xy_mean (acc_window, σx, σy, i):
    return (len(acc_window[i]) * acc_window[i][:, :2].mean(axis=0) **2 / np.array([σx**2, σy**2]))


data = pandas.read_csv('leica0.csv')
imu_data = pandas.read_csv('data.csv')

t = (data.iloc[:, 0].to_numpy() - imu_data.iloc[0, 0]) * 1e-9
t_imu = (imu_data.iloc[:, 0].to_numpy() - imu_data.iloc[0, 0]) * 1e-9
pos_m = data.iloc[:, 1:4].to_numpy()  # columns 1,2,3: x, y, z (m)

keep = t >= 0          # True/False for every sample
t, pos_m = t[keep], pos_m[keep]

t_imu = np.round(t_imu, 3)
vel_t = t[1:-1]
acc_t = t[2:-2]
CAL = (acc_t >= 22) & (acc_t <= 31)

cutoff = 0.1

interval = []
vel = []
acc = []
window_acc = []

i = 0
while i + 2 < len(t):
    c1 = t[i+1] - t[i]
    c2 = t[i+2] - t[i+1]

    slope_1 = (pos_m[i+1] - pos_m[i])/c1
    slope_2 = (pos_m[i+2] - pos_m[i+1])/c2

    min = np.minimum(c1,c2)
    c1 = c1/min
    c2 = c2/min

    vel.append((slope_1*c2 + slope_2*c1)/(c1+c2))
    i += 1

i = 0
while i + 2 < len(vel_t):
    c1 = vel_t[i + 1] - vel_t[i]
    c2 = vel_t[i + 2] - vel_t[i + 1]

    slope_1 = (vel[i + 1] - vel[i]) / c1
    slope_2 = (vel[i + 2] - vel[i + 1]) / c2

    min = np.minimum(c1, c2)
    c1 = c1 / min
    c2 = c2 / min

    acc.append((slope_1 * c2 + slope_2 * c1) / (c1 + c2))
    i += 1
acc = np.array(acc)
σx = np.std(acc[CAL][:, 0],axis=0,ddof=1)
σy = np.std(acc[CAL][:, 1],axis=0,ddof=1)


i = 0
j = 0

while j + 1 < len(acc_t):
    j += 1
    if 0.5 - cutoff <= acc_t[j] - acc_t[i] <= 0.5 + cutoff:
        interval.append([acc_t[i], acc_t[j]])
        in_window = (acc_t >= interval[-1][0]) & (acc_t <= interval[-1][1])
        window_acc.append(acc[in_window])
        df_scatter = len(window_acc[-1]) - 1
        threshold_scatter = chi2.ppf(0.95, df_scatter)
        threshold_mean = chi2.ppf(0.95, 1)
        chi_scatter = chi_squared_acc_xy_scatter(window_acc, σx, σy, -1)
        chi_mean = chi_squared_acc_xy_mean(window_acc, σx, σy, -1)
        if chi_scatter[0] < threshold_scatter and chi_scatter[1] < threshold_scatter and chi_mean[0] < threshold_mean and chi_mean[1] < threshold_mean:
            print("still")
        else:
            print("accelerating horizontally")
        i += 1
    elif acc_t[j] - acc_t[i] > 0.5 + cutoff:
        i += 1

print(len(interval))