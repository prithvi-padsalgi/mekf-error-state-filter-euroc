import numpy as np

import propogation as mekf   # runs the whole filter once, then use mekf.<variable>

NIS = []
for i in range (len(mekf.surprise_list)):
    NIS.append(np.dot((mekf.surprise_list[i]).T,np.linalg.solve(mekf.S_list[i], mekf.surprise_list[i])))
print(np.mean(NIS))
print(np.sqrt(np.diag(mekf.V)) * 1000) # mm -> m
print(np.std(mekf.surprise_list, axis=0) * 1000)
print(np.mean(mekf.surprise_list, axis=0) * 1000)

