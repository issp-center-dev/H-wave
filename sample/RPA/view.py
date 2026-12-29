"""Plot the one-orbital RPA sample on its 32 x 32 mesh.

The indices 0 and 1 below label up and down spin of the same orbital.
"""

import os, sys
import numpy as np
import itertools
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D



file_chi0q = 'output/chi0q.npz'
file_chiq  = 'output/chiq.npz'

def load_static(filename, key):
    """the zero-frequency slice, whichever frequencies are stored"""
    data = np.load(filename)
    return data[key][list(data['freq_index']).index(data['nmat'] // 2)]

chi0q = load_static(file_chi0q, 'chi0q')
chiq  = load_static(file_chiq, 'chiq')

nx,ny = 32,32
T = 1.0
norb = 1
ns = 2
nd = ns * norb

kx = np.arange(nx) * np.pi * 2 / nx
ky = np.arange(ny) * np.pi * 2 / ny

def density_block(chi):
    """chi[q][a,b] between the densities of a and b, for both stored layouts:
    chi[q][a,ap,b,bp] (calc_scheme = "general") and chi[q][a,b] ("reduced")"""
    return np.einsum("qaabb->qab", chi) if chi.ndim == 5 else chi

chi00 = density_block(chiq)[:, 0, 0].reshape(nx,ny)
chi01 = density_block(chiq)[:, 0, 1].reshape(nx,ny)

chis = chi00 - chi01
chic = chi00 + chi01

chi0 = density_block(chi0q)[:, 0, 0].reshape(nx,ny)

for i,j in itertools.product(range(nx),range(ny)):
    print(kx[i], ky[j], chi0[i,j].real, chic[i,j].real, chis[i,j].real)

X, Y = np.meshgrid(kx, ky, indexing="ij")   # arrays are (qx, qy)


dict_chi = {"chi0":chi0.real, "chic": chic.real, "chis":chis.real}

for name in ["chi0", "chic", "chis"]:
    fig = plt.figure(figsize = (8, 8))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_xlabel("kx", size = 16)
    ax.set_ylabel("ky", size = 16)

    ax.set_zlabel(name, size = 16)

    # 曲面を描画
    ax.plot_surface(X, Y, dict_chi[name], cmap = "summer")

    plt.savefig(name+".png".format(T), format="png", dpi=300)
    plt.close()
    
    
