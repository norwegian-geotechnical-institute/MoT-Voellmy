#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

"""

from test_Beta_mod import *
import matplotlib.pyplot as plt

x = []
P_of_x = []
x_of_P = []

for k in range(1001):
	x.append(0.001*k)
	P_of_x.append(incompbeta(2, 5, 0.001*k))
	x_of_P.append(invincompbeta(0.001*k, 2, 5))

plt.plot(x, P_of_x, label='Incomplete Beta function')
plt.plot(x, x_of_P, label='Inverse Incomplete Beta function')
plt.legend()
plt.show()

