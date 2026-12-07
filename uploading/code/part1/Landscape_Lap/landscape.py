import anndata
import numpy as np
import pandas as pd
import seaborn as sns
import sys
import os
import dynamo as dyn
dyn.dynamo_logger.main_silence()

from scipy.ndimage import gaussian_filter

import warnings
warnings.filterwarnings('ignore')

#模拟带有白色背景的 ggplot2 绘图样式
dyn.configuration.set_figure_params('dynamo', background='white')

adata= anndata.read("E:/term2/ultimate/data/step1_velo_vfield_New.h5ad")

VecFld = adata.uns['VecFld_umap']


def vector_field_function(x, VecFld=VecFld, dim=None, kernel="full", X_ctrl_ind=None):
    """Learn an analytical function of vector field from sparse single cell samples on the entire space robustly.

		Reference: Regularized vector field learning with sparse approximation for mismatch removal, Ma, Jiayi, etc. al, Pattern Recognition
		"""

    x = np.array(x).reshape((1, -1))
    if np.size(x) == 1:
        x = x[None, :]
    K = dyn.vf.utils.con_K(x, VecFld["X_ctrl"], VecFld["beta"])

    if X_ctrl_ind is not None:
        C = np.zeros_like(VecFld["C"])
        C[X_ctrl_ind, :] = VecFld["C"][X_ctrl_ind, :]
    else:
        C = VecFld["C"]

    K = K.dot(C)
    return K

import time

import math
# from scipy.integrate import odeint
from scipy.interpolate import griddata

time_start = time.time()  # 开始计时

VecFnc = vector_field_function
x_lim = [-4.5, 15.0]
y_lim = [0.4, 16.0]
xyGridSpacing = 1
dt = 1e-1
tol = 1e-2  # Tolerance to test for convergence.    if abs(Pot - Pot_old) > tol: print(1, "Warning: not converged!\n")
numTimeSteps = 2000000
starttime = 100000

Tra_grid = 200

numPaths = int(np.diff(x_lim) / xyGridSpacing + 1) * int(np.diff(y_lim) / xyGridSpacing + 1)

# Initialize "path" variable matrices
x_path = np.zeros((numPaths, numTimeSteps))
y_path = np.zeros((numPaths, numTimeSteps))  # y-coord. along path

F_x = np.zeros((numPaths, numTimeSteps))
F_y = np.zeros((numPaths, numTimeSteps))

num_tra = np.zeros((Tra_grid, Tra_grid))
total_Fx = np.zeros((Tra_grid, Tra_grid))
total_Fy = np.zeros((Tra_grid, Tra_grid))

path_tag = np.ones((numPaths, 1), dtype="int")  # tag for given path (to denote basin of attraction)
# ** initialized to 1 for all paths **

# Initialize "Path counter" to 1
path_counter = 0

# Assign array to keep track of no. of paths per attractor
numPaths_att = None

# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Loop over x-y grid

# sigma = 1.0  # Standard deviation.
# mu = 0.0  # Mean.
# tau = 0.05  # Time constant.
D = 0.26  # noise size
for i in np.arange(x_lim[0], x_lim[1], xyGridSpacing):
    for j in np.arange(y_lim[0], y_lim[1], xyGridSpacing):

        # *** Init conds for given (x,y) ***
        # Initialize coords.
        x0 = i
        y0 = j

        # Initialize "path" variables
        x_p = x0
        y_p = y0

        # Initialize global arrays (time t = 0 counts as "time step #1")
        x_path[path_counter, 0] = x_p
        y_path[path_counter, 0] = y_p

        dxdt, dydt = VecFnc([x_p, y_p])

        F_x[path_counter, 0] = dxdt
        F_y[path_counter, 0] = dydt

        # Evaluate potential (Integrate) over trajectory from init cond to  stable steady state
        for n_steps in np.arange(1, numTimeSteps):
            print(path_counter, n_steps)

            # update dxdt, dydt

            dxdt, dydt = VecFnc([x_p, y_p])

            # update x, y
            # dx = dxdt * dt + dt * np.sqrt(2*D) * ((-(x_p - mu) / tau) + sigma * np.sqrt(2. / tau) * np.sqrt(dt) * np.random.randn())
            # dy = dydt * dt + dt * np.sqrt(2*D) * ((-(y_p - mu) / tau) + sigma * np.sqrt(2. / tau) * np.sqrt(dt) * np.random.randn())

            dx = dxdt * dt + np.sqrt(2 * D) * np.sqrt(dt) * np.random.randn()
            dy = dydt * dt + np.sqrt(2 * D) * np.sqrt(dt) * np.random.randn()

            # dx = dxdt * dt
            # dy = dydt * dt

            x_p = x_p + dx
            y_p = y_p + dy

            # if x_p < x_lim[0]:
            #     x_p = x_lim[0]
            # if y_p < x_lim[0]:
            #     y_p = y_lim[0]

            if x_p < x_lim[0]:
                x_p = 2 * x_lim[0] - x_p
            if y_p < y_lim[0]:
                y_p = 2 * y_lim[0] - y_p

            if x_p > x_lim[1]:
                x_p = 2 * x_lim[1] - x_p
            if y_p > y_lim[1]:
                y_p = 2 * y_lim[1] - y_p

            dxdt, dydt = VecFnc([x_p, y_p])
            F_x[path_counter, n_steps] = dxdt
            F_y[path_counter, n_steps] = dydt

            x_path[path_counter, n_steps] = x_p
            y_path[path_counter, n_steps] = y_p

            if n_steps > starttime:
                A = int((x_p - x_lim[0]) * Tra_grid / (x_lim[1] - x_lim[0]))
                B = int((y_p - y_lim[0]) * Tra_grid / (y_lim[1] - y_lim[0]))
                if A < Tra_grid and B < Tra_grid:
                    # 			A = math.floor((x_p - x_lim[0]) * Tra_grid / (x_lim[1] - x_lim[0]))
                    #           B = math.floor((y_p - y_lim[0]) * Tra_grid / (y_lim[1] - y_lim[0]))
                    num_tra[A, B] = num_tra[A, B] + 1;
                    total_Fx[A, B] = total_Fx[A, B] + dxdt
                    total_Fy[A, B] = total_Fy[A, B] + dydt

        path_counter = path_counter + 1


# 概率分布
p_tra = num_tra / np.sum(num_tra)

# 对概率密度进行平滑
sigma = 1.0
p_smooth = gaussian_filter(p_tra, sigma=sigma)

# 重新归一化
p_smooth = p_smooth / np.sum(p_smooth)

# 避免 log(0)
epsilon = 1e-12
pot_U = -np.log(p_smooth + epsilon)

# 势能整体平移，让最低点为 0，方便解释
pot_U = pot_U - np.nanmin(pot_U)

# 截断极端高势能，避免图像破碎
upper = np.nanpercentile(pot_U, 99)
pot_U[pot_U > upper] = upper

# 计算平均力场，避免除以 0
mean_Fx = np.divide(
    total_Fx,
    num_tra,
    out=np.full_like(total_Fx, np.nan),
    where=num_tra != 0
)

mean_Fy = np.divide(
    total_Fy,
    num_tra,
    out=np.full_like(total_Fy, np.nan),
    where=num_tra != 0
)

xlin = np.linspace(x_lim[0], x_lim[1], Tra_grid)
ylin = np.linspace(y_lim[0], y_lim[1], Tra_grid)
Xgrid, Ygrid = np.meshgrid(xlin, ylin)

output_dir = "E:/term2/ultimate/data/New_final/"
os.makedirs(output_dir, exist_ok=True)

np.savetxt(os.path.join(output_dir, "num_tra.csv"), num_tra, delimiter=",")
np.savetxt(os.path.join(output_dir, "total_Fx.csv"), total_Fx, delimiter=",")
np.savetxt(os.path.join(output_dir, "total_Fy.csv"), total_Fy, delimiter=",")
np.savetxt(os.path.join(output_dir, "p_tra.csv"), p_tra, delimiter=",")
np.savetxt(os.path.join(output_dir, "p_smooth.csv"), p_smooth, delimiter=",")
np.savetxt(os.path.join(output_dir, "pot_U_raw.csv"), pot_U_raw, delimiter=",")
np.savetxt(os.path.join(output_dir, "pot_U.csv"), pot_U, delimiter=",")
np.savetxt(os.path.join(output_dir, "mean_Fx.csv"), mean_Fx, delimiter=",")
np.savetxt(os.path.join(output_dir, "mean_Fy.csv"), mean_Fy, delimiter=",")
np.savetxt(os.path.join(output_dir, "Xgrid.csv"), Xgrid, delimiter=",")
np.savetxt(os.path.join(output_dir, "Ygrid.csv"), Ygrid, delimiter=",")

time_end = time.time()    #结束计时
time_c= time_end - time_start   #运行所花时间
print('time cost', time_c, 's')



