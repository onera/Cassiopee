# - close (pyTree) -
import Generator.PyTree as G
import CPlot.PyTree as CPlot

a = G.cart((0,0,0),(1,1,1),(18,28,3))
CPlot.display([a], mode='mesh')
CPlot.close()
