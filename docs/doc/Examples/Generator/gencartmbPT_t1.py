# - gencartmb (pyTree) -
import Generator.PyTree as G
import Converter.PyTree as C
import KCore.test as test

#-------------------------------------------------------
# user data
#-------------------------------------------------------
# -- body meshes --
a = G.cylinder((0.,0.,0.), 0.5, 1., 360., 0., 10., (20,20,10))
a = C.addBC2Zone(a, 'wall1','BCWall','jmin')
a = C.addBC2Zone(a, 'match1','BCMatch','imin',a,'imax',[1,2,3])
a = C.addBC2Zone(a, 'match2','BCMatch','imax',a,'imin',[1,2,3])
a = C.fillEmptyBCWith(a,'overlap','BCOverlap')

# In : step of the finest Cartesian grid
h = 1.e-1
# In : distance from the body
Dfar = 10.

# In : number of points per level:
# here 4 levels, but the last one is computed automatically
nlvl = [5,5,5] # nlvl[0] : coarse grid

# returns the list of zones corresponding to the Cartesian grids
t = C.newPyTree(['Bodies','Cart']); t[2][1][2].append(a)
t = C.initVars(t,'Density',2.)
t = C.initVars(t,'centers:cellN',1.)
t[2][1] = C.addState(t[2][1], 'Mach', 0.6)
zones = G.gencartmb(t[2][1], h, Dfar, nlvl)
t[2][2][2] += zones
test.testT(t,1)
