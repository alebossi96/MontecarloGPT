import subprocess
import matplotlib.pyplot as plt
import numpy as np

# Define the range of x values and the step size
x_values = np.arange(1, 100, 10)

# Loop over the x values and execute the bash command
for x in x_values:
    # Call the bash command with the current x value and step size of 10
    subprocess.call(["./main", "0", str(x)])

# Plot the results
fig, ax = plt.subplots()

# Loop over the x values again and plot the corresponding data
for x in x_values:
    # Load the data from the file
    data = np.loadtxt(str(x))

    # Plot the data
    ax.plot(data, label="x={}".format(x))

# Add labels and legend to the plot
ax.set_xlabel("Time")
ax.set_ylabel("Value")
ax.set_title("Results")
ax.legend()

plt.show()
