# - display (pyTree) -
# Test post-processing shaders
import Geom.PyTree as D
import CPlot.PyTree as CPlot
import Converter.PyTree as C
import KCore.test as test

LOCAL = test.getLocal()

a = D.sphere((0,0,0), 1., N=50)
CPlot.display(a, mode='render', offscreen=2)

# Gamma
CPlot.display(a, gamma=0.3, offscreen=2, export=LOCAL+'/out.png')
CPlot.finalizeExport(2)
test.testF(LOCAL+'/out.png', 1)
CPlot.setState(gamma=1.)

# DOF
CPlot.display(a, dof=1, offscreen=2, export=LOCAL+'/out2.png')
CPlot.finalizeExport(2)
test.testF(LOCAL+'/out2.png', 2)
CPlot.setState(dof=0)

# sharpen
#CPlot.display(a, sharpenPower=0.5, offscreen=2, export=LOCAL+'/out3.png')
#CPlot.finalizeExport(2)
#test.testF(LOCAL+'/out3.png', 3)
#CPlot.setState(sharpenPower=-0.5)

# ACE
CPlot.display(a, toneMapping=1, offscreen=2, export=LOCAL+'/out4.png')
CPlot.finalizeExport(2)
test.testF(LOCAL+'/out4.png', 4)

# Filmic
CPlot.display(a, toneMapping=2, offscreen=2, export=LOCAL+'/out5.png')
CPlot.finalizeExport(2)
test.testF(LOCAL+'/out5.png', 5)

# Uchimura
CPlot.display(a, toneMapping=3, offscreen=2, export=LOCAL+'/out6.png')
CPlot.finalizeExport(2)
test.testF(LOCAL+'/out6.png', 6)
