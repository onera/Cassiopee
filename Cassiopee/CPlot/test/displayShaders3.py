# - display (pyTree) -
# Display of shaders 2 (solid mode)
import Geom.PyTree as D
import CPlot.PyTree as CPlot
import Transform.PyTree as T
import Converter.PyTree as C
import time

a = D.sphere((0,0,0), 1.)
a = C.initVars(a, '{F}={CoordinateX}*{CoordinateX}+{CoordinateY}*{CoordinateY}')
a = CPlot.addRender2Zone(a, material='Metal', color='White')

b = T.translate(a, (0,2.5,0))
b = CPlot.addRender2Zone(b, material='Marble', color='Blue')

c = T.translate(a, (0,5.,0))
c = CPlot.addRender2Zone(c, material='Granite', color='Brown')

d = T.translate(a, (0,0,-2.5))
d = CPlot.addRender2Zone(d, material='Metal', color='Iso:F')

e = T.translate(a, (0,2.5,-2.5))
e = CPlot.addRender2Zone(e, material='Marble', color='Iso:F')

f = T.translate(a, (0,5,-2.5))
f = CPlot.addRender2Zone(f, material='Granite', color='Iso:F')

t = C.newPyTree(['Base',a,b,c,d,e,f])

# Shader tests
CPlot.display(t, mode=2) # mode=2 activates shaders
time.sleep(2)

# Addition of overlay mesh
CPlot._addRender2Zone(t, meshOverlay=1)
CPlot.display(t, mode=2)
time.sleep(2)

# Addition of blending
CPlot._addRender2Zone(t, meshOverlay=0)
for i in range(30):
    CPlot._addRender2Zone(t, blending=1.-i*1./30.)
    CPlot.display(t, mode=2)
    time.sleep(0.1)
