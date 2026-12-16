# - getEmptyBC (pyTree) -
# 3D BE
import Converter.PyTree as C
import Converter.Internal as Internal
import Generator.PyTree as G
import KCore.test as test

# On a zone
a = G.cartHexa((0.,0.,0.), (0.1, 0.1, 0.1), (11, 21, 21))
a = C.initVars(a,'F',1.); a = C.initVars(a,'centers:G',2.)
wins = C.getEmptyBC(a)
test.testO(wins, 1)
a = C.addBC2Zone(a, 'wall1', 'BCWall', faceList=wins)
test.testT(a, 11)

# On a list of zones
b = G.cartTetra((1., 0.2, 0.), (0.1, 0.1, 0.1), (11, 21, 21))
wins = C.getEmptyBC([a, b])
test.testO(wins, 2)

# On a tree
t = C.newPyTree(['Base']); t[2][1][2] += [a, b]
t = C.initVars(t,'F',1.); t = C.initVars(t,'centers:G',2.)
t[2][1] = C.addState(t[2][1], 'Mach', 0.6)
wins = C.getEmptyBC(t)[0]
test.testO(wins, 3)
zones = Internal.getZones(t)
for i, z in enumerate(zones):
    if wins[i]:
        C._addBC2Zone(z, f'inlet{i+1:d}', 'BCFarfield', faceList=wins[i])
test.testT(t, 31)

# On a tree after call to fillEmptyBCWith
b = G.cartTetra((1., 0.2, 0.), (0.1, 0.1, 0.1), (11, 21, 21))
t = C.newPyTree(['Base']); t[2][1][2] += [a, b]
t = C.initVars(t,'F',1.); t = C.initVars(t,'centers:G',21.)
t[2][1] = C.addState(t[2][1], 'Mach', 0.6)
t = C.fillEmptyBCWith(t, 'wall', 'BCWall')
wins = C.getEmptyBC(t)
test.testO(wins, 4)
