# Pure-DP inverse for the two-letter recursion of Mahloujifar et al. (ICML 2025), Appendix B.
from math import exp
def reject_fd(m,c,r,eta):
 if c==0:return False
 scale=.05*r/m
 R=scale*c/r
 H=scale*(r-c)/r
 z=exp(eta)
 for i in reversed(range(c)):
  inc=max(0., R/z-H,1.-z*(1.-R)-H)
  R+=inc*i/(r-i)
  H+=inc
  if R+H>r/m:return True
 return False

