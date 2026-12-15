import pandas as pd
import matplotlib.pyplot as plt
import math as math
from pathlib import Path

data_folder = Path(__file__).resolve().parent.parent / "BaselineTrajectories" / "Heating"
df = pd.read_csv(data_folder / "cone_gamma-5deg_V7.8239kms_alpha0.0deg_trajectory_heating.csv")
plt.grid(True)

plt.ylabel('Stagnation Point Heat flux (W/cm^2)')
plt.plot(df['Time'], df['q_stag_Wcm2'],"r",label="Stagnation Point Heating")
plt.xlabel("Time (s)")
plt.twinx()
plt.plot(df['Time'], df['q_ref_Wcm2'],'b',label ="Reference heating at x = 0.875m")
plt.ylabel('Reference Point Heat flux (W/cm^2)')


plt.figlegend()


plt.show()


df = pd.read_csv(data_folder / "conoid_gamma-5deg_V7.8239kms_alpha18.0deg_trajectory_heating.csv")
plt.grid(True)

plt.ylabel('Stagnation Point Heat flux (W/cm^2)')
plt.plot(df['Time'], df['q_stag_Wcm2'],"r",label="Stagnation Point Heating")

plt.twinx()
plt.plot(df['Time'], df['q_ref_Wcm2'],'b',label ="Reference heating at x = 0.875m")
plt.ylabel('Reference Point Heat flux (W/cm^2)')
plt.xlabel("Time (s)")
plt.figlegend()

plt.show()

#Also doing some calcs here
a = 1.5
b =1 
L = 1.75

t=5.986 
t = t/100 
tpsVolumeCone = 1.0 / 3.0 * math.pi * (a * b * L - (a - t) * (b - t) * (L - t));
print(tpsVolumeCone)
#tpsVolumeConoid = 15.0/16.0 * (a * b * L - (a - t) * (b - t) * (L - t));