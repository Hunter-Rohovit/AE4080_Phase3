import pandas as pd
import matplotlib.pyplot as plt

# Input file
heating_file = r"C:\Users\Hunter Rohovit\Desktop\AE4080 Project\AE4080 Project Phase3\OptimizedTrajectories\conoid_gamma-10deg_V7.3452kms_alpha24.0deg_trajectory_heating.csv"

# Read data
heating = pd.read_csv(heating_file)

# Extract heating data
time = heating.iloc[:, 0]
q_stag = heating.iloc[:, 1]
q_ref = heating.iloc[:, 2]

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
fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)

# Stagnation-point heat flux
axes[0].plot(
    time,
    q_stag,
    color="#0072B2",
    linewidth=1.8,
    linestyle="-",
    label="Stagnation Point"
)

axes[0].set_title("Stagnation Point Heating Profile", pad=12)

# Reference-point heat flux
axes[1].plot(
    time,
    q_ref,
    color="#0072B2",
    linewidth=1.8,
    linestyle="-",
    label="Reference Point"
)

axes[1].set_title("Reference Point Heating Profile", pad=12)

# Common axis formatting
for ax in axes:

    ax.set_xlabel("Time (s)", fontsize=14)
    ax.set_ylabel(r"Heat Flux (W/cm$^2$)", fontsize=16)

    # Axis limits and ticks
    ax.set_xlim(0, 900)
    ax.set_ylim(bottom=0)

    ax.set_xticks(range(0, 901, 100))

    ax.tick_params(axis="x", labelsize=13)
    ax.tick_params(axis="y", labelsize=14, labelleft=True)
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

# Adjust spacing
fig.tight_layout(w_pad=2.5)

# Save figures
fig.savefig(
    r"C:\Users\Hunter Rohovit\Downloads\Optimized_Conoid_Heating_Profiles.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    r"C:\Users\Hunter Rohovit\Downloads\Optimized_Conoid_Heating_Profiles.pdf",
    bbox_inches="tight"
)

plt.show()