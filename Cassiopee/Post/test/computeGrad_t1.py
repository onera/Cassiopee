# - computeGrad (array) -
import Converter as C
import Post as P
import Generator as G
import KCore.test as test

def F(x,y): return 2*x+x*y

# 3D structured case
ni = 30; nj = 40; nk = 3
m = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, 'ro', F, ['x','y'], isVectorized=True)
p = P.computeGrad(m, 'ro') # p is defined on centers
test.testA([p], 1)

# 2D structured case
ni = 10; nj = 20; nk = 1
m2 = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m2 = C.initVars(m2, 'ro', F, ['x','y'], isVectorized=True)
p2 = P.computeGrad(m2, 'ro') # p is defined on centers
test.testA([p2], 2)

# test on a list
p3 = P.computeGrad([m,m2], 'ro') # p is defined on centers
test.testA(p3, 3)
