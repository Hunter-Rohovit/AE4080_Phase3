import pandas as pd
import matplotlib.pyplot as plt

# Input file
conoid_file = r"C:\Users\Hunter Rohovit\Desktop\AE4080 Project\AE4080 Project Phase3\sweep_trajectories_v2\conoid_gamma-10deg_V7.3452kms_alpha24.0deg_trajectory.csv"

# Read data
conoid = pd.read_csv(conoid_file)

# Extract trajectory data
velocity = conoid["Velocity"]
altitude = conoid["Altitude"]
time = conoid["Time"]

# Figure formatting
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 13,
    "axes.titlesize": 16,
    "axes.labelsize": 14,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "legend.fontsize": 14,
    "mathtext.fontset": "stix",
    "figure.facecolor": "white",
    "axes.facecolor": "white"
})

# Create comparison plots
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Altitude vs. velocity
axes[0].plot(
    velocity,
    altitude,
    color="#0072B2",
    linewidth=1.8,
    linestyle="-",
    label="Optimized Conoid Trajectory"
)

axes[0].set_title("Altitude vs. Velocity", pad=12)
axes[0].set_xlabel("Velocity (m/s)", fontsize=14)
axes[0].set_xlim(0, 9000)
axes[0].set_xticks(range(0, 9001, 2000))

# Altitude vs. time
axes[1].plot(
    time,
    altitude,
    color="#0072B2",
    linewidth=1.8,
    linestyle="-",
    label="Optimized Conoid Trajectory"
)

axes[1].set_title("Altitude vs. Time", pad=12)
axes[1].set_xlabel("Time (s)", fontsize=14)
axes[1].set_xlim(0, 900)
axes[1].set_xticks(range(0, 901, 100))

# Common axis formatting
for ax in axes:

    ax.set_ylabel("Altitude (m)", fontsize=16)

    ax.set_ylim(0, 140000)
    ax.set_yticks(range(0, 140001, 20000))

    ax.tick_params(axis="x", labelsize=13)
    ax.tick_params(axis="y", labelsize=14)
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
    ncol=1,
    fontsize=14,
    frameon=False,
    bbox_to_anchor=(0.5, 0.01),
    columnspacing=2.5,
    handlelength=3
)

# Adjust spacing
fig.tight_layout(
    rect=[0, 0.10, 1, 1],
    w_pad=2.5
)

# Save figures
fig.savefig(
    r"C:\Users\Hunter Rohovit\Downloads\Optimized_Conoid_Trajectory_Comparison.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    r"C:\Users\Hunter Rohovit\Downloads\Optimized_Conoid_Trajectory_Comparison.pdf",
    bbox_inches="tight"
)

plt.show()