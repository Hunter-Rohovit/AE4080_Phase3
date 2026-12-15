import pandas as pd
import matplotlib.pyplot as plt

# Read data
filename = r"C:\Users\Hunter Rohovit\Downloads\ConoidSweep.csv"
df = pd.read_csv(filename)

# Get angles of attack
alphaVals = sorted(df["Alpha_deg"].unique())

# Figure formatting
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 15,
    "axes.titlesize": 17,
    "axes.labelsize": 17,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "legend.fontsize": 16,
    "mathtext.fontset": "stix",
    "figure.facecolor": "white",
    "axes.facecolor": "white"
})

# Color palette
colors = [
    "#0072B2",  # Alpha = 12 deg
    "#56B4E9",  # Alpha = 14 deg
    "#009E73",  # Alpha = 16 deg
    "#000000",  # Alpha = 18 deg (baseline)
    "#E69F00",  # Alpha = 20 deg
    "#D55E00",  # Alpha = 22 deg
    "#CC79A7"   # Alpha = 24 deg
]

# Plot parameters
plots = [
    ("qmax_stag_Wcm2", "Peak Stagnation Heat Flux",
     r"$\dot{q}_{max,stag}$ (W/cm$^2$)"),

    ("qmax_ref_Wcm2", "Peak Reference Heat Flux (X = 0.875 m)",
     r"$\dot{q}_{max,ref}$ (W/cm$^2$)"),

    ("qload_stag_Jcm2", "Stagnation Heat Load",
     r"$Q_{stag}$ (J/cm$^2$)"),

    ("qload_ref_Jcm2", "Reference Heat Load (X = 0.875 m)",
     r"$Q_{ref}$ (J/cm$^2$)")
]

# Create 2x2 subplot figure
fig, axes = plt.subplots(2, 2, figsize=(14, 9))
axes = axes.flatten()

# Generate plots
for ax, (column, title, ylabel) in zip(axes, plots):

    for i, alpha in enumerate(alphaVals):

        # Get data for current angle of attack
        data = df[df["Alpha_deg"] == alpha]
        data = data.sort_values("Gamma_deg")

        ax.plot(
            data["Gamma_deg"],
            data[column],
            color=colors[i],
            linestyle="-",
            marker="o",
            linewidth=1.8,
            markersize=3.5,
            markeredgewidth=0,
            label=rf"$\alpha = {alpha:g}^\circ$"
        )

    # Axis labels and titles
    ax.set_xlabel(
        r"Initial Flight Path Angle, $\gamma_0$ (deg)",
        fontsize=16
    )
    ax.set_ylabel(ylabel, fontsize=18)
    ax.set_title(title, fontsize=17, pad=12)

    # Axis limits and ticks
    ax.set_xlim(-10.2, -1.8)
    ax.set_xticks(range(-10, -1))

    ax.tick_params(axis="x", labelsize=15)
    ax.tick_params(axis="y", labelsize=16)
    ax.tick_params(top=True, right=True)

    # Grid formatting
    ax.grid(
        True,
        linestyle="-",
        linewidth=0.7,
        color="#B0B0B0",
        alpha=0.5
    )
    ax.set_axisbelow(True)

# Shared legend
handles, labels = axes[0].get_legend_handles_labels()

fig.legend(
    handles,
    labels,
    loc="lower center",
    ncol=len(alphaVals),
    fontsize=20,
    frameon=False,
    bbox_to_anchor=(0.5, 0.01),
    columnspacing=1.5,
    handlelength=2.5
)

# Adjust subplot spacing
fig.tight_layout(
    rect=[0, 0.09, 1, 1],
    h_pad=2.0,
    w_pad=2.5
)

# Save figures
fig.savefig(
    "Conoid_Heating_Sweep.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    "Conoid_Heating_Sweep.pdf",
    bbox_inches="tight"
)

plt.show()