import montecarlomodule as mc
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import ks_2samp
from scipy.stats import expon
from scipy.optimize import curve_fit
mu_s_1 = 10
for g in [0]:
    mu_s = mu_s_1/(1-g)
    cos_angle, tcspc, dl, z_t = mc.simulate(g, mu_s)
    plt.plot(tcspc/np.sum(tcspc[50:]), label = str(g))
plt.legend()
plt.show()
x = np.arange(0,len(dl))/(mu_s*1000/20.)
plt.plot(cos_angle)
plt.show()
plt.plot(x,dl)
tau = expon.fit(dl)[1]
print(tau/(mu_s*1000/20.))
def exp_func(x, tau):
    return np.exp(-x*tau)

# Fit the exponential function to the data and extract the estimated value of tau
popt, pcov = curve_fit(exp_func, x, dl/dl[0])
tau = popt[0]
print(tau)
plt.show()


x = np.arange(-1000,1002, 2)/1001
def henyey_greenstein(cos_theta, g):
    return (1 - g**2) / (4 * np.pi * (1 + g**2 - 2 * g * cos_theta)**(3/2))

# Step 4: Plot the empirical and theoretical distributions to visually inspect their similarity
y = cos_angle/np.sum(cos_angle)
plt.plot(x, y, label="Empirical Distribution")
y_teo = henyey_greenstein(x, g) #perchè non è normalizzata?
plt.plot(x, y_teo/np.sum(y_teo), label="Henyey-Greenstein Fit")
plt.legend()
plt.xlabel("cos_angle")
plt.ylabel("Density")
plt.show()

# Step 5 (Optional): Use a statistical test to quantitatively evaluate the goodness of fit
D, p_value = ks_2samp(y, henyey_greenstein(x, g))
print(f"KS Test Statistic: {D}, p-value: {p_value}")



for i in range(10):
    phot = z_t[i]
    plt.plot(phot[:,1], phot[:,0])

plt.show()
z_t_sorted = sorted(z_t, key=lambda arr: arr[-1, 1])


for i in range(3000,3030):
    phot = z_t_sorted[i]
    plt.plot(phot[:,1], np.abs(phot[:,0]))
    
plt.show()
np.savez("z_t_sorted_280725.npz", *z_t_sorted)
for i in range(1,5):
    z_t_subset = z_t_sorted[i*10000:(i*10000+1000)]

    # Step 1: Get global time bounds
    t_min = min(phot[0,1] for phot in z_t_subset if len(phot) > 0)
    t_max = max(phot[-1,1] for phot in z_t_subset if len(phot) > 0)
    t_common = np.linspace(t_min, t_max, 200)

    # Step 2: Interpolate |z| to the common time grid
    interpolated_z = []
    for phot in z_t_subset:
        if len(phot) < 2:
            continue  # can't interpolate a single point
        t = phot[:,1]
        z = np.abs(phot[:,0])
        z_interp = np.interp(t_common, t, z)
        interpolated_z.append(z_interp)

    # Step 3: Stack and average
    interpolated_z = np.array(interpolated_z)
    z_mean = interpolated_z.mean(axis=0)
    z_std = interpolated_z.std(axis=0)

    # Step 4: Plot mean and shaded std
    plt.plot(t_common, z_mean, label="Mean |z(t)|")
    #plt.fill_between(t_common, z_mean - z_std, z_mean + z_std, alpha=0.3, label="±1 std")
    plt.xlabel("Time")
    plt.ylabel("|Z position|")
    plt.legend()
    plt.grid(True)
plt.show()




z_t_sort = np.sort(z_t, axis = 1)


for i in range(10):
    mean = np.mean(np.abs(z_t_sort[(i*100):(100*(i+1)), :,0]), axis = 0 )
    plt.plot(mean)

plt.show()

for i in range(10):
    mean = np.mean(z_t_sort[(i*100):(100*(i+1)), :,0], axis = 0 )
    plt.plot(mean)

plt.show()
