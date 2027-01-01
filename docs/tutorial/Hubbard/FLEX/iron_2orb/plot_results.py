#!/usr/bin/env python3
"""Generate figures for the iron pnictide 2-orbital FLEX tutorial.

Run after completing the FLEX calculation:
    $ hwave input.toml
    $ python plot_results.py
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from hwave.results import read_flex_sigma, read_spin_charge


def main():
    channels = read_spin_charge("input.toml")
    nx, ny = channels.q.shape[:2]
    result = read_flex_sigma("input.toml")
    sigma = result.sigma
    iw0 = sigma.shape[1] // 2  # lowest positive Matsubara frequency

    # q-grid
    qx = np.arange(nx) * 2.0 * np.pi / nx
    qy = np.arange(ny) * 2.0 * np.pi / ny
    QX, QY = np.meshgrid(qx, qy, indexing='ij')

    # Spin-free FLEX: sum all density pairs (aa, bb), including a != b.
    # In the reduced layout read_spin_charge uses just one spin block.
    iv0 = channels.freq.static_position
    chi_s_total = channels.chi_s_total[iv0].real
    chi_c_total = channels.chi_c_total[iv0].real

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    im0 = axes[0].pcolormesh(QX / np.pi, QY / np.pi,
                              chi_s_total.reshape(nx, ny),
                              shading="auto", cmap="hot_r")
    axes[0].set_xlabel(r"$q_x / \pi$")
    axes[0].set_ylabel(r"$q_y / \pi$")
    axes[0].set_title(r"Spin $\chi_s(\mathbf{q})$")
    axes[0].set_aspect("equal")
    plt.colorbar(im0, ax=axes[0])

    im1 = axes[1].pcolormesh(QX / np.pi, QY / np.pi,
                              chi_c_total.reshape(nx, ny),
                              shading="auto", cmap="hot_r")
    axes[1].set_xlabel(r"$q_x / \pi$")
    axes[1].set_ylabel(r"$q_y / \pi$")
    axes[1].set_title(r"Charge $\chi_c(\mathbf{q})$")
    axes[1].set_aspect("equal")
    plt.colorbar(im1, ax=axes[1])

    plt.tight_layout()
    plt.savefig("chi_spin_charge.png", dpi=150, bbox_inches="tight")
    plt.close()
    print("Saved chi_spin_charge.png")

    # --- Fig 2: Orbital-resolved self-energy Im Sigma(k, iw0) ---
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    orb_titles = [r"$\mathrm{Im}\,\Sigma_{d_{xz}}(\mathbf{k}, i\omega_0)$",
                   r"$\mathrm{Im}\,\Sigma_{d_{yz}}(\mathbf{k}, i\omega_0)$"]
    for idx in range(2):
        im_sig = sigma[0, iw0, :, idx, idx].imag.reshape(nx, ny)
        im = axes[idx].pcolormesh(QX / np.pi, QY / np.pi, im_sig,
                                   shading="auto", cmap="RdBu_r")
        axes[idx].set_xlabel(r"$k_x / \pi$")
        axes[idx].set_ylabel(r"$k_y / \pi$")
        axes[idx].set_title(orb_titles[idx])
        axes[idx].set_aspect("equal")
        plt.colorbar(im, ax=axes[idx])

    plt.tight_layout()
    plt.savefig("sigma_orbital.png", dpi=150, bbox_inches="tight")
    plt.close()
    print("Saved sigma_orbital.png")

    # --- Fig 3: Self-energy vs Matsubara frequency ---
    # The reader checks the input temperature against beta in green.npz.
    shown = slice(iw0, iw0 + 20)
    wn = result.freq.values[shown]

    # k-points: Gamma, M=(pi,0), X=(pi,pi)
    k_gamma = 0
    k_M = (nx // 2) * ny
    k_X = (nx // 2) * ny + ny // 2

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    orb_names = [r"$d_{xz}$", r"$d_{yz}$"]
    ylabels = [r"$\mathrm{Im}\,\Sigma_{d_{xz}}(i\omega_n)$",
               r"$\mathrm{Im}\,\Sigma_{d_{yz}}(i\omega_n)$"]
    for idx in range(2):
        for k_idx, k_label, color in [(k_gamma, r"$\Gamma$", "C0"),
                                        (k_M, r"$M=(\pi,0)$", "C1"),
                                        (k_X, r"$X=(\pi,\pi)$", "C2")]:
            im_sig = sigma[0, shown, k_idx, idx, idx].imag
            axes[idx].plot(wn, im_sig, "o-", markersize=3,
                           label=k_label, color=color)

        axes[idx].set_xlabel(r"$\omega_n$")
        axes[idx].set_ylabel(ylabels[idx])
        axes[idx].set_title("Orbital " + orb_names[idx])
        axes[idx].legend(fontsize=8)
        axes[idx].grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig("sigma_matsubara_orbital.png", dpi=150, bbox_inches="tight")
    plt.close()
    print("Saved sigma_matsubara_orbital.png")

    # --- Summary ---
    q_peak = np.argmax(chi_s_total)
    qx_p = (q_peak // ny) * 2.0 * np.pi / nx
    qy_p = (q_peak % ny) * 2.0 * np.pi / ny
    print(f"\nSpin susceptibility peak: q=({qx_p/np.pi:.2f}pi, "
          f"{qy_p/np.pi:.2f}pi), value={chi_s_total[q_peak]:.4f}")
    print(f"  chi_s(pi,0) = {chi_s_total[(nx//2)*ny]:.4f}")
    print(f"  chi_s(0,pi) = {chi_s_total[ny//2]:.4f}")
    print(f"  chi_s(pi,pi) = {chi_s_total[(nx//2)*ny + ny//2]:.4f}")


if __name__ == "__main__":
    main()
