# - computeDiff (pyTree) -
import Converter.PyTree as C
import Post.PyTree as P
import Generator.PyTree as G
import KCore.test as test

def F(x):
    return (x > 5.)

def celln(y):
    return (y > 5.)

#-------------------------------
# centers 2D structured
#-------------------------------
ni = 30; nj = 40; nk = 1
m = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, 'Density', F, ['CoordinateX'], isVectorized=True)
m = C.node2Center(m, 'Density')
m = P.computeDiff(m, 'centers:Density')
test.testT(m,1)

# Taking cellN into account
m = C.initVars(m, 'cellN', celln, ['CoordinateY'], isVectorized=True)
m = C.node2Center(m, 'cellN')
m = P.computeDiff(m, 'centers:Density')
test.testT(m,2)

#-------------------------------
# centers 3D structured
#-------------------------------
ni = 30; nj = 40; nk = 11
m = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1./(nk-1)), (ni,nj,nk))
m = C.initVars(m, 'Density', F, ['CoordinateX'], isVectorized=True)
m = C.node2Center(m,'Density')
m = P.computeDiff(m,'centers:Density')
test.testT(m,3)
#
# Taking cellN into account
m = C.initVars(m, 'cellN', celln, ['CoordinateY'], isVectorized=True)
m = C.node2Center(m, 'cellN')
m = P.computeDiff(m, 'centers:Density')
test.testT(m,4)
