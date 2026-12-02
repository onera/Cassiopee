# - writeImages (pyTree) -
import Roms.Driver as D

T1 = D.Part('test')

radius = T1.Scalar('radius', 1.)
radius.range = [0.1, 2., 0.1]

circle1 = T1.Circle('circle1', (0,0,0), radius)

sketch1 = T1.Sketch('sketch1', [circle1])

T1.solve()

T1.instantiate({'radius':1.})

D.DRIVER.writeImages()
#D.DRIVER.plot()
