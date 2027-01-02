# - createGlobalHook (array) -
import Converter as C
import KCore.test as test

def F(z):
    # with indirection
    hook = C.createGlobalHook(z, 'elementCenters', 1)
    #C.freeHook(hook)

def G(z):
    # without indirection
    hook = C.createGlobalHook(z, 'elementCenters', 0)
    C.freeHook(hook)

#test.stdTestA(F)
test.stdTestA(G)
