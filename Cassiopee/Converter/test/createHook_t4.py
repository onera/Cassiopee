# - createHook (array) -
import Converter as C
import KCore.test as test

def F(z):
    hook = C.createHook(z, 'elementCenters')
    C.freeHook(hook)

test.stdTestA(F)
