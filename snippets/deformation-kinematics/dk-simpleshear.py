import numpy as np
from specfabpy import kinematics

plane = 1 # plane of shear: 0=yz, 1=xz, 2=xy
tau   = 1 # time taken in seconds for parcel to a reach shear strain of 1 (45 deg shear angle)

ugrad = kinematics.simpleshear_ugrad(plane, tau) # velocity gradient
D, W = kinematics.ugrad_to_D_and_W(ugrad)        # strain-rate and spin tensor

t = 1 # some specific time of interest
gamma = kinematics.simpleshear_gamma(tau, t)    # shear angle at time t
F     = kinematics.simpleshear_F(plane, tau, t) # deformation gradient tensor at time t
eps   = kinematics.F_to_strain(F)               # strain tensor at time t
