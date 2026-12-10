# -*- coding: utf-8 -*-
"""
Creates look-up tables with Beta PDF for use with Voellmy_pro.

Interactive input:
    N       Number of regular intervals in CPDF values
    x_min   Lower bound of stochastic variable
    x_max   Upper bound of stochastic variable
    sdev    Standard deviation of PDF
    ofn     Output file name

Output:     ASCII file with table, fromatted for Voellmy_pro

Author: Dieter Issler (NGI), using code from LHSbeta.py by Zhongqiang Liu
"""

from numpy import linspace
from scipy.stats import beta   

# Ask the user for input:

N = int(input("Number of intervals:  "))
x_min = float(input("Lower bound (< 1):    "))
x_max = float(input("Upper bound (> 1):    "))
stdev = float(input("Standard deviation:   "))
ofn   = input("Name of output file:  ")

# Determine the parameters of the corresponding Beta distribution:

r = 1.0 - x_min
s = x_max - 1.0
p = (r*s/stdev**2 - 1.0) * r / (r+s)
q = p * s / r
print("p =", p, "  q =", q)

# Calculate the values of the cumulative Inverse Beta distribution:

P = linspace(0.0, 1.0, num=N+1, endpoint=True)
print(P)
x = beta(a=p, b=q, loc=x_min, scale=x_max-x_min).ppf(P)
print(x)

# Write the table to file:

with open(ofn, 'w') as f:
    f.write("# File:                 " + ofn + "\n")
    f.write("# PDF type:             Beta\n")
    f.write("# Mean:                 1.0\n")
    f.write("# Lower limit:          {:.3f}\n".format(x_min))
    f.write("# Upper limit:          {:.3f}\n".format(x_max))
    f.write("# Standard deviation:   {:.3f}\n".format(stdev))
    f.write("# CDF interval:         uniform\n")
    f.write("# Number of entries:    {:d}\n".format(N+1))
    for i in range(N+1):
        f.write("{:7.5f} {:7.5f}\n".format(P[i], x[i]))

quit()

from scipy.stats import beta   
from pyDOE import lhs

# number of monte carlo simulations
ncases = 10

# two shape factors for each beta distribution, should be defined case by case
shape1 = [2, 2, 2, 2]
shape2 = [2, 2, 2, 2]

# lower and upper bounds for each parameter
lower_bounds = [0.5, 0.7, 0.7, 0.5]
upper_bounds  = [2, 1.5, 1.7, 2.0]

# number of random variables
num_para = len(shape1)

# generate random numbers for uniform distribution with LHS
design = lhs(num_para, samples=ncases)

# convert to beta distribution using inverse transform sampling
for i in range(num_para):
    design[:, i] = beta(a=shape1[i], b=shape2[i], loc=lower_bounds[i], scale=upper_bounds[i]-lower_bounds[i]).ppf(design[:, i])


# Write the parameters to a txt file
fid = open('input_param_lhs_Beta.txt', 'w')
fid.write('case \t h_0 \t m_u \t k \t tau_c\n')
for i in range(ncases):
    fid.write('%d \t %s \t %s \t %s \t %s \n' %(i+1,design[i,0],design[i,1],design[i,2],design[i,3]))
fid.close()
