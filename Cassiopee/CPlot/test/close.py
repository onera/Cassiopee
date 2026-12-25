# - close (array) -
import Generator as G
import CPlot

a = G.cart((0,0,0),(1,1,1),(18,28,3))
CPlot.display(a, mode='mesh')
CPlot.close()

# do it twice to show we can redisplay later
CPlot.display(a, mode='mesh')
CPlot.close()
