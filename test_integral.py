import numpy as np
import matplotlib.pyplot as plt

def f(g, x):
    return (1-g**2)/(2*g)*(1/(1-g)-1/np.sqrt(1+g**2-2*g*x))
"""   
2*g*y/(1-g**2) = 1/(1-g)-1/np.sqrt(1+g**2-2*g*x)
1/(1-g) - 2*g*y/(1-g**2) = 1/np.sqrt(1+g**2-2*g*x)
1/(1/(1-g) - 2*g*y/(1-g**2)) = np.sqrt(1+g**2-2*g*x)
(1/(1/(1-g) - 2*g*y/(1-g**2)))**2 = 1+g**2-2*g*x
1+g**2 - (1/(1/(1-g) - 2*g*y/(1-g**2)))**2  = 2*g*x
"""
def f_1(g, y):
    return (1+g**2 - (1/(1/(1-g) - 2*g*y/(1-g**2)))**2)/(2*g)
"""
y = (1-x)/2
2*y = (1-x)
x = 1-2*y
"""
def f_2(g, y):
    return 1-2*y
def f_3(g, y):
    return (1+g**2)/(2*g) - ((g**2-1)/(2*g*y-g-1))**2/(2*g)

g = 0.99
x= np.linspace(0,1, int(1e5))
plt.plot(x, f_1(g,x))
plt.plot(x, f_3(g,x))
plt.show()
