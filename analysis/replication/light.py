"""Companion mass and light that make |k| of the two eligible new stars, for an assumed primary mass. After the test."""
import numpy as np; from scipy.optimize import brentq
for n, k, a0, plx, P in (('TYC 9244-433-1', 2.255, 4.46, 4.16, 2010.434), ('TYC 2660-164-1', 2.028, 3.01, 3.73, 1548.249)):
    for M in (2., 2.5, 3.):
        f = (k*a0/plx)**3/(P/365.25)**2; m = brentq(lambda m: m**3/(M+m)**2-f, .01, 50); B = m/(M+m); b = B*(1-1/k); print(n, 'M1', M, 'M2 %.2f q %.2f' % (m, m/M), 'share of light %.2f' % b, 'light ratio %.2f' % (b/(1-b)), 'main sequence L~M^4 ratio %.2f' % (m/M)**4)
