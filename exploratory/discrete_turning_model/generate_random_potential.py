#!/usr/bin/env python
# ==============================================================================
# Gaussian random field by random-phase synthesis (discrete turning model)
#
# Usage: python generate_random_potential.py <domain> <rho> <fourier_interval> <seed> <maxwell|fixed_speed>
# Writes ./data/<mode>/random_V_<domain>_<rho>_<fourier_interval>/seed_<seed>/random_potential.txt,
# the file read by discrete_turning_model.ipynb. V0 = 1.
# Exploratory code (earlier model, method or study); not run during curation. See exploratory/README.md.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

# coding: utf-8

# In[12]:


import numpy as np
import matplotlib.pyplot as plt
import matplotlib
import sys
import os

domain, rho, fourier_interval, seed, sim = int(float(sys.argv[1])), float(sys.argv[2]), int(float(sys.argv[3])), int(float(sys.argv[4])), sys.argv[5]

V0 = 1

if sim == "maxwell":
    if not os.path.exists("./data/maxwell/random_V_{}_{}_{}".format(domain, rho, fourier_interval)):
        os.makedirs("./data/maxwell/random_V_{}_{}_{}".format(domain, rho, fourier_interval))
    if not os.path.exists("./data/maxwell/random_V_{}_{}_{}/seed_{}".format(domain, rho, fourier_interval, seed)):
        os.makedirs("./data/maxwell/random_V_{}_{}_{}/seed_{}".format(domain, rho, fourier_interval, seed))
elif sim == "fixed_speed":
    if not os.path.exists("./data/fixed_speed/random_V_{}_{}_{}".format(domain, rho, fourier_interval)):
        os.makedirs("./data/fixed_speed/random_V_{}_{}_{}".format(domain, rho, fourier_interval))
    if not os.path.exists("./data/fixed_speed/random_V_{}_{}_{}/seed_{}".format(domain, rho, fourier_interval, seed)):
        os.makedirs("./data/fixed_speed/random_V_{}_{}_{}/seed_{}".format(domain, rho, fourier_interval, seed))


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

# Save the generated random potential array into a txt file
if sim == "maxwell":
    np.savetxt("./data/maxwell/random_V_{}_{}_{}/seed_{}/random_potential.txt".format(domain, rho, fourier_interval, seed), V.real)
elif sim == "fixed_speed":
    np.savetxt("./data/fixed_speed/random_V_{}_{}_{}/seed_{}/random_potential.txt".format(domain, rho, fourier_interval, seed), V.real)

# Plots of V(x, y), and check that Im(V) should always vanish
# plt.contourf(X, Y, V.real, cmap=matplotlib.cm.coolwarm, origin='upper')
# plt.colorbar()
# plt.title('Real part of V(x, y)')
# plt.show()

# plt.contourf(X, Y, V.imag, cmap=matplotlib.cm.coolwarm)
# plt.colorbar()
# plt.title('Imaginary part of V(x, y)')
# plt.show()

