import pandas as pd
import matplotlib.pyplot as plt

# Input files
cone_file = r"C:\Users\Hunter Rohovit\Downloads\cone_trajectory.csv"
conoid_file = r"C:\Users\Hunter Rohovit\Downloads\conoid_trajectory.csv"

# Read data
cone = pd.read_csv(cone_file)
conoid = pd.read_csv(conoid_file)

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

vehicles = [
    (cone, "Elliptic Cone Trajectory"),
    (conoid, "Bi-Parabolic Conoid Trajectory")
]

for ax, (df, title) in zip(axes, vehicles):

    # Numerical trajectory (columns B and D)
    numerical = df.iloc[:, [1, 3]].dropna()
    velocity = numerical.iloc[:, 0]
    altitude = numerical.iloc[:, 1]

    # Dr. Dec's trajectory (columns F and G)
    reference = df.iloc[:, [5, 6]].dropna()
    altitude_ref = reference.iloc[:, 0]
    velocity_ref = reference.iloc[:, 1]

    # Dr. Dec's reference trajectory
    ax.plot(
        velocity_ref,
        altitude_ref,
        color="#0072B2",
        linewidth=1.8,
        linestyle="-",
        label="Dr. Dec's Trajectory"
    )

    # Numerical trajectory
    ax.plot(
        velocity,
        altitude,
        color="#D62728",
        linewidth=1.8,
        linestyle="-",
        label="Numerically Calculated Trajectory"
    )

    # Titles and axis labels
    ax.set_title(title, pad=12)
    ax.set_xlabel("Velocity (m/s)", fontsize=14)
    ax.set_ylabel("Altitude (m)", fontsize=16)

    # Axis limits and ticks
    ax.set_xlim(0, 9000)
    ax.set_ylim(0, 140000)

    ax.set_xticks(range(0, 9001, 2000))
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
    ncol=2,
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
    r"C:\Users\Hunter Rohovit\Downloads\Baseline_Trajectory_Comparison.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    r"C:\Users\Hunter Rohovit\Downloads\Baseline_Trajectory_Comparison.pdf",
    bbox_inches="tight"
)

plt.show()