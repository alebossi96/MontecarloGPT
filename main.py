import matplotlib.pyplot as plt
import numpy as np
import math

class obj_det:
    def __init__(self, x,y,z, r):
        self.x = x
        self.y = y
        self.z = z
        self.r = r
d = obj_det(0,0,0,0.01)
import montecarlomodule as mc

for g in [ -0.9, -0.5, 0, 0.5, 0.9]:
    res = mc.mc(g,10, d)
    time = np.arange(0,len(res[0]))/1e3
    plt.plot(time, res[0], label = "$g$" +str(g))
plt.legend()
plt.show()


