import subprocess
import matplotlib.pyplot as plt
import numpy as np

# Define the range of x values and the step size
x_values = [[0 ,10], [0.5, 20], [0.9, 100]]
"""
# Loop over the x values and execute the bash command
for x in x_values:
    # Call the bash command with the current x value and step size of 10
    subprocess.call(["./main", str(x[0]), str(x[1])])
"""
# Plot the results
fig, ax = plt.subplots()

# Loop over the x values again and plot the corresponding data
for x in x_values:
    # Load the data from the file
    data = np.loadtxt(str(x[1]))
    print(np.sum(data))
    # Plot the data
    ax.plot(data, label="x={}".format(x[1]))

# Add labels and legend to the plot
ax.set_xlabel("Time")
ax.set_ylabel("Value")
ax.set_title("Results")
ax.legend()

plt.show()
