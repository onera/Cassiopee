# - evalPosition (array)  -
import RigidMotion as R
import KCore.test as test
from math import *

# Coordinates of rotation center in absolute frame
def centerAbs(t): return [t, 0, 0]

# Coordinates of rotation center in relative frame
def centerRel(t): return [5, 5, 0]

# Rotation matrix
def rot(t):
    omega = 0.1
    m = [[cos(omega*t), -sin(omega*t), 0],
         [sin(omega*t), cos(omega*t),  0],
         [0,            0,             1]]
    return m

# Complete motion
def F(t): return (centerAbs(t), centerRel(t), rot(t))

test.stdTestA(R.evalPosition, 3., F)
