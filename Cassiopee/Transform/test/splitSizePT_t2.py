# - splitSize (pyTree) -
import Generator.PyTree as G
import Transform.PyTree as T
import Converter.PyTree as C
import Connector.PyTree as X
import KCore.test as test

import numpy

# Multigrid with BCMatch
t = C.newPyTree(['Base'])
a = G.cart((0,0,0),(1,1,1),(51,21,11)); a[0] = 'cart1'
a2 = T.translate(a,(46,0,0)); a2[0] = 'cart2'
a3 = T.translate(a,(-50,0,0)); a3[0] = 'cart3'
a = C.addBC2Zone(a,'overlap1','BCOverlap','imax')
a2 = C.addBC2Zone(a2,'overlap2','BCOverlap','imin')
t[2][1][2] += [a,a2,a3]
t = C.fillEmptyBCWith(t,'wall','BCWall')
t[2][1] = C.addState(t[2][1], 'EquationDimension', 3)
t = T.splitSize(t, 700)
t = X.connectMatch(t)
test.testT(t, 1)

# Multigrid with BCMatchPeriodic
a = G.cylinder((0.,0.,0.), 0.1, 1., 0., 45., 5., (11,11,11))
C._initVars(a,'F',1.); C._initVars(a,'centers:G',2.)
C._addBC2Zone(a,'wall','BCWall','jmin')
C._addBC2Zone(a,'overlap','BCOverlap','jmax')
b = G.cylinder((0.,0.,0.), 0.1, 1., 45., 90., 5., (11,11,11)); b[0] = 'cyl2'
C._initVars(b,'F',1.); C._initVars(b,'centers:G',2.)
C._addBC2Zone(b,'wall','BCWall','jmin')
C._addBC2Zone(b,'overlap','BCOverlap','jmax')

# unitAngle = 'Degree'
t = C.newPyTree(['Base', a ,b])
C._addState(t[2][1], 'EquationDimension', 3)
t[2][1] = X.connectMatchPeriodic(t[2][1], rotationCenter=[0.,0.,0.], rotationAngle=[0.,0.,90.], unitAngle='Degree')
t = T.splitSize(t, 700)
test.testT(t, 2)

# unitAngle = 'Radian'
t = C.newPyTree(['Base', a ,b])
C._addState(t[2][1], 'EquationDimension', 3)
t[2][1] = X.connectMatchPeriodic(t[2][1], rotationCenter=[0.,0.,0.], rotationAngle=[0.,0.,numpy.pi/2], unitAngle='Radian')
t = T.splitSize(t, 700)
test.testT(t, 3)