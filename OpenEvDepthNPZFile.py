import numpy as np
import matplotlib.pyplot as plt
from plot_utils import prettify, autoscale_fonts

data = np.load("Outputs/EVDepth_data.npz")
z, E = data["z"], data["E"]

fig, ax = plt.subplots(figsize=(9, 6))
ax.set_xlabel(r"Depth [$\mu$m]")
ax.set_ylabel(r"Energy [MeV]")
ax.set_title(r"$^{37}$Ar Energy vs. Depth in 1 $\mu$m Si + 87 $\mu$m Al")

# Initial full-range histogram
def draw_hist(xlim, ylim):
    # Remove old quadmesh so we don't stack plots
    for coll in list(ax.collections):
        coll.remove()
    ax.hist2d(
        z, E,
        bins=[200, 150],
        range=[xlim, ylim],
        cmap="jet",
        cmin=1,
    )
    fig.canvas.draw_idle()

xlim0 = (0, 88)
ylim0 = (np.min(E), np.max(E))
draw_hist(xlim0, ylim0)
ax.set_xlim(xlim0)
ax.set_ylim(ylim0)

# Flag to prevent infinite recursion when updating limits
updating = False
def on_limits_changed(_ax):
    global updating
    if updating:
        return
    updating = True
    draw_hist(ax.get_xlim(), ax.get_ylim())
    updating = False

ax.callbacks.connect("xlim_changed", on_limits_changed)
ax.callbacks.connect("ylim_changed", on_limits_changed)

prettify(ax)
autoscale_fonts(fig)

plt.tight_layout()
plt.show()