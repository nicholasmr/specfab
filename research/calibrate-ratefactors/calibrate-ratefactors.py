# N. M. Rathmann, 2025-

# Reproduce calibration plot by Richards et al. (2021) plot + additional calibrations

import numpy as np
import matplotlib.pyplot as plt
from specfabpy import utils, parameters

plt.rcParams.update({
    "text.usetex": True,
    "text.latex.preamble": r"\usepackage{mathpazo}",
    "font.family": "serif",
    "font.size": 12,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "legend.fancybox": False,
    "legend.edgecolor": "k",
    "legend.framealpha": 1.0,
})

cb, co, cy = "#0072BD", "#D95319", "#EDB120"

T = np.linspace(-32, -5, 100)
iota = 0*T + 1

fig, (ax1, ax2) = plt.subplots(
    2, 1, sharex=True, figsize=(5.6, 3.7),
    gridspec_kw=dict(height_ratios=[2.15, 1], hspace=0.2),
)

# setting ugrad=None in the calls below gives the temperature-activation of DDRX and CDRX in isolation (no strain-rate dependence)

lw = 2.2
ax1.plot(T, iota, "-",  color=cb, lw=lw, label=r"$\iota$")
ax1.plot(T, utils.Gamma0_Richards21(None, T),   "-",  color=co, lw=lw, label=r"$\tilde{\Gamma}_0$ (R21)")
ax1.plot(T, utils.Gamma0_Lilien23_lab(None, T), "--", color=co, lw=lw, label=r"$\tilde{\Gamma}_0$ (L21, lab)")
ax1.plot(T, utils.Gamma0_Lilien23_EDC(None, T), ":",  color=co, lw=lw, label=r"$\tilde{\Gamma}_0$ (L21, EDC)")

ax2.plot(T, utils.Lambda0_Richards21(None, T), "-",  color=cy, lw=lw, label=r"$\tilde{\Lambda}_0$ (R21)")
ax2.plot(T, utils.Lambda0_Richards23(None, T), "--", color=cy, lw=lw, label=r"$\tilde{\Lambda}_0$ (R23)")


ax1.set_ylim(0.3, 6)
ax1.set_yticks([0.3, 1, 2, 3, 4, 5])
ax1.set_yticklabels(["0.3", "1", "2", "3", "4", "5"])

ax2.set_ylim(0, 0.3)
ax2.set_yticks([0, 0.1, 0.2, 0.3])
ax2.set_yticklabels(["0", "0.1", "0.2", "0.3"])
ax2.set_xlim(-32, -4.6)
ax2.set_xticks([-30, -25, -20, -15, -10, -5])
ax2.set_xlabel(r"$T\,(^\circ\mathrm{C})$")

kw = dict(handlelength=1.5, borderaxespad=0.3, labelspacing=0.25, frameon=True, fancybox=False)
ax1.legend(loc="upper left", **kw)
ax2.legend(loc="upper left", **kw)

fig.savefig("calibrate-ratefactors.png", dpi=200, bbox_inches="tight", pad_inches=0.1)

