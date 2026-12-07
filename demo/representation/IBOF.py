import numpy as np
from specfabpy import state, golf
lm, nlm_len = state.get_lm(4) # L=4 is sufficient

### Determine <c^2> (:=a2) from radar-derived Delta lambda
l1 = 0   # lambda_1 = 0 (Gerber's approximation)
dl = 0.5 # Delta lambda = lambda_2 - lambda_1
a2 = np.diag([l1, l1+dl, 1-dl-2*l1]) # structure tensor <c^2> in eigenframe
a4 = golf.a4_IBOF(a2) # Elmer/Ice IBOF closure for <c^4> given <c^2>
