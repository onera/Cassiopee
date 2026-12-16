# - maskXRay (pyTree) -
# output piercing points
import Connector.PyTree as X
import Geom.PyTree as D
import Transform.PyTree as T

# returns the pierced points in 'NODE' form
surf = D.sphere((0,0,0), 0.5, 20)
surf = T.rotate(surf,(0.,0.,0.),(0.,1.,0.),90.)
xray = X.maskXRay__(surf)
