#!/usr/bin/env python
# ==============================================================================
# Kernel-steering pipeline: Gaussian random field by random-phase synthesis
#
# Usage (from the pipeline folder): python src/generate_random_potential.py <task_name> <seed>
# Reads domain, rho and fourier_interval from the task JLD2 file (h5py) and writes
# random_potential_temp.txt in the task folder. Amplitude V0 = domain * fourier_interval / 1000.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

# coding: utf-8

# In[12]:


import numpy as np
import sys
import os
import h5py

task_name, seed = sys.argv[1], int(float(sys.argv[2]))
os.chdir("./data/random_potential_simulation")
os.chdir(task_name)
f = h5py.File("simulation_data.jld2", "r")
_, domain, rho, fourier_interval = f["task_info"][()]
# print(f["task_info"].value)

# V0 = 1
V0 = domain*fourier_interval/1000

np.random.seed(seed)

x_min, x_max, y_min, y_max, interval_x, interval_y = -1*domain, domain, -1*domain, domain, fourier_interval, fourier_interval

x = np.linspace(x_min, x_max, interval_x)
y = np.linspace(y_min, y_max, interval_y)

X, Y = np.meshgrid(x, y)

# Autocorrelation function
def c(x, y, V0, rho):
    return V0**2 * np.exp(-(x**2+y**2)/rho**2)

# Only apply for even interval_x and interval_y, zero paddings and symmetry about the origin needed for real output
matrix1 = np.random.rand(X.shape[0]//2-1, X.shape[1]//2-1)
matrix2 = np.random.rand(X.shape[0]//2-1, X.shape[1]//2-1)
phi1 = np.c_[np.zeros((X.shape[0]//2-1, 1)), matrix1, np.zeros((X.shape[0]//2-1, 1)), matrix2]
matrix3 = -np.flipud(np.fliplr(matrix2))
matrix4 = -np.flipud(np.fliplr(matrix1))
phi2 = np.c_[np.zeros((X.shape[0]//2-1, 1)), matrix3, np.zeros((X.shape[0]//2-1, 1)), matrix4]
phi = np.r_[np.zeros((1, X.shape[1])), phi1, np.zeros((1, X.shape[1])), phi2] 

# Discrete autocorrelation function in terms of numpy arrays
C = c(X, Y, V0, rho)

phase = np.exp(2j*np.pi*phi)

# Generated V(x, y) in discrete numpy array form
V = np.fft.ifft2(np.power(np.fft.fft2(C), 0.5)*phase)

np.savetxt("random_potential_temp.txt", V.real)