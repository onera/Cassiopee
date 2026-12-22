# - display (pyTree) -
# Test post-processing shaders
import Geom.PyTree as D
import CPlot.PyTree as CPlot
import Converter.PyTree as C
import time

a = D.sphere((0,0,0), 1., N=50)
CPlot.display(a, mode='render')

# Gamma
CPlot.setState(gamma=0.3)
time.sleep(1.)
CPlot.setState(gamma=1.)

# DOF
CPlot.setState(dof=1)
time.sleep(1.)
CPlot.setState(dof=0)

# sharpen
CPlot.setState(sharpenPower=0.5)
time.sleep(1.)
CPlot.setState(sharpenPower=-0.5)

# ACE
CPlot.setState(toneMapping=1)
time.sleep(1.)

# Filmic
CPlot.setState(toneMapping=2)
time.sleep(1.)

# Uchimura
CPlot.setState(toneMapping=3)
time.sleep(1.)