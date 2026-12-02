from certify import *
from cert_theta import Theta_over_t
for n in (5,6,7,8):
    certify(Theta_over_t(n,n),label="Theta_{%d,%d}(r,t)/t"%(n,n))
