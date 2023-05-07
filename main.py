import matplotlib.pyplot as plt
import numpy as np

# Load data from file
for n in ["-0.9", "0", "0.9"]:
    data = np.loadtxt(n)
    # Plot the curve
    t = np.arange(0,len(data))/1e3


    plt.plot(t,data, label = n)

plt.xlabel("Time [ns]")
plt.ylabel("Counts")
plt.legend()
plt.title("TPSF Curve")
plt.show()

