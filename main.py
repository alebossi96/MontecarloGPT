import matplotlib.pyplot as plt
import numpy as np
import math

class obj_det:
    def __init__(self, x,y,z, r):
        self.x = x
        self.y = y
        self.z = z
        self.r = r
d = obj_det(1,0,0,0.1)
import montecarlomodule as mc

for mu_s in [ 10]:
    res = mc.mc(0,mu_s, d)
    time = np.arange(0,len(res[0]))/1e3
    plt.plot(time, res[0], label = "$mu_s$" +str(mu_s))
    plt.show()
    plt.plot( res[1])
    plt.show()


