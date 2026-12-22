# - display (array) -
# display offscreen using OpenGL
import CPlot
import Geom as D
import os

a = D.sphere((0,0,0), 1.0, N=200)
b = D.sphere((0,1,0), 0.8, N=200)

# direct export
CPlot.display(a, mode=0, offscreen=2, export='out.png')
CPlot.finalizeExport(2)

# composite export
CPlot.display(a, mode=0, offscreen=3, export='out2.png')
CPlot.finalizeExport(3)
CPlot.display(b, mode=0, offscreen=4, export='out2.png')
CPlot.finalizeExport(4)

os._exit(0)
