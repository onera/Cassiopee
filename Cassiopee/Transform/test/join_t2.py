# - join (array) -
import Converter as C
import Transform as T
import Generator as G
import KCore.test as test

# test 2D
# interface (im,1)
a1 = G.cart((0.,0.,0.), (1.,1.,1.), (11,11,1) )
a2 = G.cart((0.,10.,0.), (1.,1.,1.), (11,11,1) )
a2 = T.reorder(a2,(1,3,2))
a = T.join (a1, a2)
test.testA([a],1)

# with fields at centers
a1 = C.initVars(a1,'{F}={x}+{y}**2'); a2 = C.initVars(a2,'{F}={x}+{y}**2')
ac1 = C.node2Center(a1); ac2 = C.node2Center(a2)
res = T.join (a1, a2, ac1, ac2)
test.testA(res,21)

# interface (1,im)
a1 = G.cart((0.,0.,0.), (1.,1.,1.), (11,11,1) )
a1 = T.reorder(a1,(-1,2,3))
a2 = G.cart((10.,0.,0.), (1.,1.,1.), (11,11,1) )
a2 = T.reorder(a2,(-1,2,3))
a = T.join (a1, a2)
test.testA([a],2)

# with fields at centers
a1 = C.initVars(a1,'{F}={x}+{y}**2'); a2 = C.initVars(a2,'{F}={x}+{y}**2')
ac1 = C.node2Center(a1); ac2 = C.node2Center(a2)
res = T.join (a1, a2, ac1, ac2)
test.testA(res,22)


# interface (1,1)
a1 = G.cart((0.,0.,0.), (1.,1.,1.), (11,11,1) )
a1 = T.reorder(a1,(-1,2,3))
a2 = G.cart((10.,0.,0.), (1.,1.,1.), (11,11,1) )
a = T.join (a1, a2)
test.testA([a],3)

# with fields at centers
a1 = C.initVars(a1,'{F}={x}+{y}**2'); a2 = C.initVars(a2,'{F}={x}+{y}**2')
ac1 = C.node2Center(a1); ac2 = C.node2Center(a2)
res = T.join (a1, a2, ac1, ac2)
test.testA(res,32)

# interface (im,im)
a1 = G.cart((0.,0.,0.), (1.,1.,1.), (11,11,1) )
a2 = G.cart((10.,0.,0.), (1.,1.,1.), (11,11,1) )
a2 = T.reorder(a2,(-1,2,3))
a = T.join (a1, a2)
test.testA([a],4)

# with fields at centers
a1 = C.initVars(a1,'{F}={x}+{y}**2'); a2 = C.initVars(a2,'{F}={x}+{y}**2')
ac1 = C.node2Center(a1); ac2 = C.node2Center(a2)
res = T.join (a1, a2, ac1, ac2)
test.testA(res,42)

# interface (im,jm)
a1 = G.cart((0.,0.,0.), (1.,1.,1.), (11,11,1) )
a2 = G.cart((0.,10.,0.), (1.,1.,1.), (11,1,11) )
a2 = T.reorder(a2,(-2,-1,3))
a = T.join (a1, a2)
test.testA([a],5)
# with fields at centers
a1 = C.initVars(a1,'{F}={x}+{y}**2'); a2 = C.initVars(a2,'{F}={x}+{y}**2')
ac1 = C.node2Center(a1); ac2 = C.node2Center(a2)
res = T.join (a1, a2, ac1, ac2)
test.testA(res,52)
