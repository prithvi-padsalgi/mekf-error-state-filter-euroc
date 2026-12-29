import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the main folder, where the data files are
import pandas
import numpy as np

def chi_squared_1(variance, sigma, sample_size):
    return ((sample_size - 1)*(variance)/sigma**2)
def chi_squared_2(bias, sigma, sample_size, mean):
    return (sample_size*((mean - bias)**2)/sigma**2)

data = pandas.read_csv('data.csv')

t = data.iloc[:, 0].to_numpy() * 1e-9   # column 0: timestamps, ns → s
omega_m = data.iloc[:, 1:4].to_numpy()  # columns 1,2,3: gyro x, y, z (rad/s)
acceleration_m = data.iloc[:, 4:7].to_numpy()   # columns 4,5,6: acc x, y, z (m/s^2)

t = t - t[0]
t = np.round(t,3)
dt = 0.005 #roughlt size of each discreet step

gyro_noise_density = 1.6968*10**-4
accel_noise_density = 2.0*10**-3

j = 100
i = 0

CAL = slice(22*200, 31*200) # calibration window, 22–31 s

omega_mean = omega_m[i:j].mean(axis=0)
acc_mean = acceleration_m[i:j].mean(axis=0)
bias_w = omega_m[CAL].mean(axis=0)
bias_a = acceleration_m[CAL].mean(axis=0)

sigma_wn = np.maximum(gyro_noise_density / np.sqrt(dt), omega_m[CAL].std(axis=0, ddof=1)) # comparing given values of gyro/accelerometer vs. measured std from the calibration window
sigma_an = np.maximum(accel_noise_density / np.sqrt(dt), acceleration_m[CAL].std(axis=0, ddof=1))

cut_scatter = 250 # ideal: 99 + z·√198 ≈ 127 (z=2); raised to 250 for real vibration noise
cut_mean    = 4 # z^2 for z = 2


while j + 1 < len(t):
    omega_mean = omega_mean - omega_m[i]/(j-i) + omega_m[j]/(j-i)
    acc_mean = acc_mean - acceleration_m[i]/(j-i) + acceleration_m[j]/(j-i)

    j += 1
    i += 1

    omega_var = omega_m[i:j].var(axis=0, ddof=1)
    acc_var = acceleration_m[i:j].var(axis=0, ddof=1)

    chi_w_1 = chi_squared_1(omega_var, sigma_wn, j-i)
    chi_w_2 = chi_squared_2(bias_w, sigma_wn, j-i, omega_mean)
    chi_a_1 = chi_squared_1(acc_var, sigma_an, j-i)
    chi_a_2 = chi_squared_2(bias_a, sigma_an, j-i, acc_mean)

    spinning = (chi_w_2 > cut_mean).any()
    angular_acceleration = (chi_w_1 > cut_scatter).any()
    accelerating = (chi_a_2 > cut_mean).any()
    jerk = (chi_a_1 > cut_scatter).any()

    if spinning:
        print("spinning")
    else:
        print("not spinning")

    if accelerating:
        print("accelerating")
    else:
        print("not accelerating")