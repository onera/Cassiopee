# - spirograph (array) -
import Modeler.Models as Models
import CPlot

# k in [0,1]: size of the inner circle
# l in [0,1] : size of point A
# Ns: number of curves
# N: number of points on each curve
for i in range(100):
    for j in range(100):
        k = 0.01+i*0.01; l = j*0.01
        a = Models.spirograph(k, l, Ns=10, N=100)
        CPlot.display(a)
        CPlot.setState(message='k=%g, l=%g'%(k,l))
