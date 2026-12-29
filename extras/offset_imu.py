import os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # run from the main folder, where the data files are
import numpy as np

# No ground truth here. At every Leica reading, the IMU predicts the prism is at p + R r.
# surprise_list = Leica reading - that prediction.
# So run the filter once per shift, and keep the shift with the smallest surprise.

code = open('propogation.py', encoding='utf-8').read()
assert code.count('- 0.135') == 1   # the shift line in propogation.py

shifts = np.arange(0.05, 0.255, 0.01)
spread = []

for shift in shifts:
    mekf = {}
    exec(code.replace('- 0.135', f'- {shift:.3f}'), mekf)      # the whole filter, with this shift
    surprise = np.array(mekf['surprise_list'])                 # Leica - IMU prediction, m
    spread.append(np.sqrt(np.mean(surprise**2)))               # spread from (0,0,0)
    print(f'{shift:.2f} s   {spread[-1] * 1000:.3f} mm')

offset = shifts[np.argmin(spread)]
print('offset:', round(offset, 3), 's')
