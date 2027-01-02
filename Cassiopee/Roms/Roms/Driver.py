# Parametric geometry Driver
import sympy, numpy, re, itertools
import Converter.Mpi as Cmpi
import Converter.PyTree as C
import Converter.Internal as Internal
import RigidMotion.PyTree as R
import Converter
import OCC

from Roms.Utils import convertCAD2CBL

#============================================================
# name server for creating entities with unique names
#============================================================
__NameServer__ = {}
def getName(proposedName):
    """Return unique entity name from proposed name."""
    global __NameServer__
    (name, __NameServer__) = getUniqueName(proposedName, __NameServer__)
    return name

# Returns proposedName#count
def getUniqueName2(proposedName, server, sep='#'):
    """Return proposedName#count, incrementing count from server."""
    namespl = proposedName.rsplit(sep, 1)
    if len(namespl) == 2:
        try: c = int(namespl[1]); name = namespl[0]
        except: name = proposedName
    else: name = proposedName

    if name not in server:
        name2 = name+sep+'1'
        server[name2] = 0
        server[name] = 1
        return (name2, server)
    else:
        c = server[name]; ret = 1
        while ret == 1:
            name2 = '%s'+sep+'%d'%(name,c)
            if name2 not in server: ret = 0
            else: ret = 1
            c += 1
        server[name2] = 0
        server[name] = c
        return (name2, server)

# Returns proposedNamecount
def getUniqueName(proposedName, server):
    """Return proposedNamecount, incrementing count from server."""
    if proposedName in server:
        c = server[proposedName]+1
    else:
        c = 1
    server[proposedName] = c
    return (proposedName+str(c), server)

#============================================================
# Helpers
#============================================================
# from arrays, export zone
def exportEdges(edges):
    """From arrays, export zones."""
    t = C.newPyTree(['EDGES'])
    b = Internal.getNodeFromName1(t, 'EDGES')
    for c, e in enumerate(edges):
        z = Internal.createZoneNode('edge%03d'%(c+1), e, [],
                                    Internal.__GridCoordinates__,
                                    Internal.__FlowSolutionNodes__,
                                    Internal.__FlowSolutionCenters__)
        b[2].append(z)
    return t

# if h is None, return h from hook analysis
def getH(h, hook):
    if hook is None: return [1.,1.,1.]
    if h is None:
        (hmin,hmax,hausd) = OCC.occ.analyseEdges(hook)
        h = (hmin, 2*hmax, 0.1*hausd)
    elif isinstance(h, float):
        h = [h,h,1.]
    return h

# write 3 view of input mesh list of meshes m
def writeImages__(m):
    import Generator
    import CPlot
    bb = Generator.bbox(m)
    xm = bb[0]+bb[3]
    ym = bb[1]+bb[4]
    zm = bb[2]+bb[5]
    dec = max(bb[3]-bb[0], bb[4]-bb[1])
    dec = max(dec, bb[5]-bb[2])
    dec = 2.*dec
    posEye = (xm, ym, zm)
    posCam = (xm + dec, ym, zm)
    dirCam = (0,0,1)
    CPlot.display(m, mode='Mesh', meshStyle=4, bgColor=1, viewAngle=45.,
                  posCam=posCam, posEye=posEye, dirCam=dirCam,
                  offscreen=2, export="front.png")
    CPlot.finalizeExport(2)
    posCam = (xm, ym + dec, zm)
    dirCam = (0,0,1)
    CPlot.display(m, mode='Mesh', meshStyle=4, bgColor=1, viewAngle=45.,
                  posCam=posCam, posEye=posEye, dirCam=dirCam,
                  offscreen=2, export="right.png")
    CPlot.finalizeExport(2)
    posCam = (xm, ym, zm + dec)
    dirCam = (0,1,0)
    CPlot.display(m, mode='Mesh', meshStyle=4, bgColor=1, viewAngle=45.,
                  posCam=posCam, posEye=posEye, dirCam=dirCam,
                  offscreen=2, export="top.png")
    CPlot.finalizeExport(2)
    # kill thread - reset thread?

# IN: P: parameter to interpret
# IN: name: orig name
# IN: c: orig counter
# IN: part: orig part
def interpretParameter__(P, name, c, part):
    if isinstance(P, Scalar):
        ret = P
    elif isinstance(P, float):
        ret = Scalar(name+'.P%d'%c, P, part=part)
    elif isinstance(P, int):
        ret = Scalar(name+'.P%d'%c, P, part=part)
    elif isinstance(P, tuple) and len(P) == 3:
        ret = Point(name+'.P%d'%c, P, part=part)
    elif isinstance(P, Point):
        ret = P
    elif isinstance(P, tuple) and len(P) == 2:
        ret = Vec2(name+'.P%d'%c, P, part=part)
    elif isinstance(P, Vec2):
        ret = P
    elif isinstance(P, Grid):
        ret = P
    elif isinstance(P, str):
        ret = P
    elif P is None:
        ret = None
    else:
        raise(ValueError, "Wrong argument.")
    return ret

#============================================================
class Transform:
    """Define a rigid transformation."""

    def __init__(self, name, part, position=None,
                 rotCenter=None, rotAxis=None, rotAngle=None,
                 scaleCenter=None, scaleFactor=None, reverse=False):
        self.position = None
        self.rotCenter = None
        self.rotAxis = None
        self.rotAngle = None
        self.scaleCenter = None
        self.scaleFactor = None
        self.reverse = reverse
        if position is not None:
            P = Vec3('%s.position'%name, (0.,0.,0.), part=part)
            self.position = P
            if isinstance(position, tuple) and len(position) == 3:
                posx = position[0]
                posy = position[1]
                posz = position[2]
                if isinstance(posx, float): self.position.x.v = posx
                elif isinstance(posx, int): self.position.x.v = float(posx)
                elif isinstance(posx, Scalar): self.position.x = posx
                if isinstance(posy, float): self.position.y.v = posy
                elif isinstance(posy, int): self.position.y.v = float(posy)
                elif isinstance(posy, Scalar): self.position.y = posy
                if isinstance(posz, float): self.position.z.v = posz
                elif isinstance(posz, int): self.position.z.v = float(posz)
                elif isinstance(posz, Scalar): self.position.z = posz
            elif isinstance(position, Point):
                self.position = position
            else:
                raise ValueError('set: not a valid position.')
        if rotCenter is not None:
            if isinstance(rotCenter, tuple) and len(rotCenter) == 3:
                P = Point('%s.rotCenter'%name, (0.,0.,0.), part=part)
                self.rotCenter = P
                posx = rotCenter[0]
                posy = rotCenter[1]
                posz = rotCenter[2]
                if isinstance(posx, float): self.rotCenter.x.v = posx
                elif isinstance(posx, int): self.rotCenter.x.v = float(posx)
                elif isinstance(posx, Scalar): self.rotCenter.x = posx
                if isinstance(posy, float): self.rotCenter.y.v = posy
                elif isinstance(posy, int): self.rotCenter.y.v = float(posy)
                elif isinstance(posy, Scalar): self.rotCenter.y = posy
                if isinstance(posz, float): self.rotCenter.z.v = posz
                elif isinstance(posz, int): self.rotCenter.z.v = float(posz)
                elif isinstance(posz, Scalar): self.rotCenter.z = posz
            elif isinstance(rotCenter, Point):
                self.rotCenter = rotCenter
            else:
                raise ValueError('set: not a valid rotCenter.')
        if rotAxis is not None:
            P = Vec3('%s.rotAxis'%name, (0.,0.,1.), part=part)
            self.rotAxis = P
            if isinstance(rotAxis, tuple) and len(rotAxis) == 3:
                posx = rotAxis[0]
                posy = rotAxis[1]
                posz = rotAxis[2]
                if isinstance(posx, float): self.rotAxis.x.v = posx
                elif isinstance(posx, int): self.rotAxis.x.v = float(posx)
                elif isinstance(posx, Scalar): self.rotAxis.x = posx
                if isinstance(posy, float): self.rotAxis.y.v = posy
                elif isinstance(posy, int): self.rotAxis.y.v = float(posy)
                elif isinstance(posy, Scalar): self.rotAxis.y = posy
                if isinstance(posz, float): self.rotAxis.z.v = posz
                elif isinstance(posz, int): self.rotAxis.z.v = float(posz)
                elif isinstance(posz, Scalar): self.rotAxis.z = posz
            elif isinstance(rotAxis, Point):
                self.rotCenter = rotAxis
            else:
                raise ValueError('set: not a valid rotAxis.')
        if rotAngle is not None:
            P = Scalar('%s.rotAngle'%name, 0., part=part)
            self.rotAngle = P
            if isinstance(rotAngle, float): self.rotAngle.v = rotAngle
            elif isinstance(rotAngle, int): self.rotAngle.v = float(rotAngle)
            elif isinstance(rotAngle, Scalar):
                self.rotAngle = rotAngle
            else:
                raise ValueError('set: not a valid rotAngle.')
        if scaleCenter is not None:
            P = Point('%s.scaleCenter'%name, (0.,0.,0.), part=part)
            self.scaleCenter = P
            if isinstance(scaleCenter, tuple) and len(scaleCenter) == 3:
                posx = scaleCenter[0]
                posy = scaleCenter[1]
                posz = scaleCenter[2]
                if isinstance(posx, float): self.scaleCenter.x.v = posx
                elif isinstance(posx, int): self.scaleCenter.x.v = float(posx)
                elif isinstance(posx, Scalar): self.scaleCenter.x = posx
                if isinstance(posy, float): self.scaleCenter.y.v = posy
                elif isinstance(posy, int): self.scaleCenter.y.v = float(posy)
                elif isinstance(posy, Scalar): self.scaleCenter.y = posy
                if isinstance(posz, float): self.scaleCenter.z.v = posz
                elif isinstance(posz, int): self.scaleCenter.z.v = float(posz)
                elif isinstance(posz, Scalar): self.scaleCenter.z = posz
            elif isinstance(scaleCenter, Point):
                self.scaleCenter = scaleCenter
            else:
                raise ValueError('set: not a valid scaleCenter.')
        if scaleFactor is not None:
            P = Scalar('%s.scaleFactor'%name, 1., part=part)
            self.scaleFactor = P
            if isinstance(scaleFactor, float): self.scaleFactor.v = scaleFactor
            elif isinstance(scaleFactor, int): self.scaleFactor.v = float(scaleFactor)
            elif isinstance(scaleFactor, Scalar):
                self.scaleFactor = scaleFactor
            else:
                raise ValueError('set: not a valid scaleFactor.')

    def update(self, hook):
        """Update hook with transform."""
        if self.scaleCenter is not None:
            OCC._scale(hook, self.scaleFactor.v, self.scaleCenter.v())
        if self.rotCenter is not None:
            OCC._rotate(hook, self.rotCenter.v(), self.rotAxis.v(), self.rotAngle.v)
        if self.position is not None:
            OCC._translate(hook, self.position.v())
        if self.reverse:
            ne = OCC.getNbEdges(hook)
            nf = OCC.getNbFaces(hook)
            if nf > 0:
                OCC._reverse(hook, method=1)
            else:
                OCC._reverse(hook, [], [i+1 for i in range(ne)], method=0)

    def Copy(self, name, part):
        """Copy transform."""
        return Transform(name, part, self.position,
                         self.rotCenter, self.rotAxis, self.rotAngle,
                         self.scaleCenter, self.scaleFactor, self.reverse)

#============================================================
class Scalar( sympy.core.symbol.Symbol ):
    """Define a parametric scalar."""

    def __new__(cls, name=None, value=0., part=None, **assumptions):
        if name is None: name = getName("scalar")
        obj = sympy.core.symbol.Symbol.__new__(cls, name, **assumptions)
        return obj

    # Create new scalar parameter
    # IN: name: parameter name (optional, auto-generated if None)
    # IN: value: initial value of parameter (default: 0.)
    def __init__(self, name=None, value=0., part=None):
        # scalar name is symbol name
        self.name = super().name
        # symbol sympy: self by derivation
        # instantiated value
        self.v = value
        # range
        self.range = None
        # register
        if part is not None: part.registerScalar(self)

    # Return instantiated value
    # OUT: current value of scalar parameter
    def v(self):
        """Get values."""
        return self.v

    # Set value of scalar parameter
    # IN: value: value to set
    def setv(self, value):
        """Set values."""
        self.x.v = value

    # Print content
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Print scalar parameter informations."""
        #print(" "*shift, "name", self.name)
        print(" "*shift, "value", self.v)
        if self.range is not None:
            print(" "*shift, "range", self.range)

    # Check if instantiated value are in range, return 1 if ok, 0 else
    def check(self):
        """Check that values are in range."""
        # check if value is in range
        if self.range is not None:
            if self.v < self.range[0]: return 0
            if self.v > self.range[1]: return 0
        return 1

    def Copy(self, name=None):
        """Return a copy of this scalar."""
        if name is None: name = getName(self.name+'C')
        S = Scalar(name, self.v)
        S.range = self.range
        return S

    #def __mul__(self, other):
    #    """Scalar mul."""
    #    if isinstance(other, float):
    #        if name is None: name = getName(self.name+'M')
    #        S = Scalar(name, self.v)
    #        self.part.Eq(S, self * other)
    #        return S
    #    elif isinstance(other, int):
    #        if name is None: name = getName(self.name+'M')
    #        S = Scalar(name, self.v)
    #        self.part.Eq(S, self * other)
    #        return S
    #    else:
    #        raise NotImplemented("This scalar mul is not implemented.")

    # Is parameter free? meaning that it can be set independently
    # OUT: True if parameter has a range (free), False otherwise
    def isFree(self):
        """Return true if parameter is free."""
        if self.range is not None: return True
        else: return False

Vec1 = Scalar # alias

#============================================================
class Vec2:
    """Define a parametric vector of two components."""

    # Create a vector of dim2
    # IN: name: parameter name (optional, auto-generated if None)
    # IN: value: initial value of parameter as tuple (default: (0.0,0.0))
    def __init__(self, name=None, value=(0.0,0.0), part=None):
        # name
        if name is not None: self.name = name
        else: self.name = getName("vec2")
        # parameters
        self.x = Scalar("x", value[0])
        self.y = Scalar("y", value[1])
        if part is not None: part.registerVec2(self)

    # Return value
    # OUT: tuple (x, y) of current values
    def v(self):
        """Get values."""
        return (self.x.v, self.y.v)

    # IN: valuex: x value or tuple of (x,y) if valuey is None
    # IN: valuey: y value (optional, if None valuex is expected to be a tuple)
    def setv(self, valuex, valuey=None):
        """Set values."""
        if valuey is None:
            self.x.v = valuex[0]
            self.y.v = valuey[1]
        else:
            self.x.v = valuex
            self.y.v = valuey

    # Print content
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Print vector informations."""
        print(" "*shift, "x")
        self.x.print(shift+4)
        print(" "*shift, "y")
        self.y.print(shift+4)

    # Check instantiated values
    # OUT: 1 if all values are in range, 0 otherwise
    def check(self):
        """Check that values are in range."""
        ret = self.x.check()
        if ret == 0: return 0
        ret = self.y.check()
        if ret == 0: return 0
        return 1

#============================================================
class Point:
    """Define a parametric point."""

    # Create a parametric point
    # IN: name: parameter name (optional, auto-generated if None)
    # IN: value: initial value of parameter as tuple (x,y,z) (default: (0.0,0.0,0.0))
    def __init__(self, name=None, value=(0.0,0.0,0.0), part=None):
        # name
        if name is not None: self.name = name
        else: self.name = getName("point")
        # parameters
        if isinstance(value[0], float):
            self.x = Scalar(self.name+".x", value[0], part)
        elif isinstance(value[0], int):
            self.x = Scalar(self.name+".x", float(value[0]), part)
        elif isinstance(value[0], Scalar):
            self.x = Scalar(self.name+".x", value[0].v, part)
            part.Eq(self.x, value[0])
        else:
            raise ValueError('Point: not a valid x position.')
        if isinstance(value[1], float):
            self.y = Scalar(self.name+".y", value[1], part)
        elif isinstance(value[1], int):
            self.y = Scalar(self.name+".y", float(value[1]), part)
        elif isinstance(value[1], Scalar):
            self.y = Scalar(self.name+".y", value[1].v, part)
            part.Eq(self.y, value[1])
        else:
            raise ValueError('Point: not a valid y position.')
        if isinstance(value[2], float):
            self.z = Scalar(self.name+".z", value[2], part)
        elif isinstance(value[2], int):
            self.z = Scalar(self.name+".z", float(value[2]), part)
        elif isinstance(value[2], Scalar):
            self.z = Scalar(self.name+".z", value[2].v, part)
            part.Eq(self.z, value[2])
        else:
            raise ValueError('Point: not a valid z position.')

        # register
        self.part = part
        if part is not None: part.registerPoint(self)

    # Return value
    # OUT: tuple (x, y, z) of current values
    def v(self):
        """Get values."""
        return (self.x.v, self.y.v, self.z.v)

    # IN: valuex: x value or tuple of (x,y,z) if valuey/valuez is None
    # IN: valuey: y value (optional)
    # IN: valuez: z value (optional)
    def setv(self, valuex, valuey=None, valuez=None):
        """Set values."""
        if valuey is None or valuez is None:
            self.x.v = valuex[0]
            self.y.v = valuex[1]
            self.z.v = valuex[2]
        else:
            self.x.v = valuex
            self.y.v = valuey
            self.z.v = valuez

    # Print content
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Print information on point."""
        print(" "*shift, self.x.name)
        self.x.print(shift+4)
        print(" "*shift, self.y.name)
        self.y.print(shift+4)
        print(" "*shift, self.z.name)
        self.z.print(shift+4)

    # Check instantiated values
    # OUT: 1 if all values are in range, 0 otherwise
    def check(self):
        """Check that values are in range."""
        ret = self.x.check()
        if ret == 0: return 0
        ret = self.y.check()
        if ret == 0: return 0
        ret = self.z.check()
        if ret == 0: return 0
        return 1

    # Create new point that is a copy of self
    # IN: name: name of the new point (optional)
    # OUT: new Point object copied
    def Copy(self, name=None, vector=(0.,0.,0.)):
        """Create new point copied from self."""
        if name is None: name = getName(self.name+'C')
        P = Point(name, part=self.part)
        P.x.v = self.x.v
        P.y.v = self.y.v
        P.z.v = self.z.v
        if self.x.range is not None:
            Eq(P.x, self.x, part=self.part)
        if self.y.range is not None:
            Eq(P.y, self.y, part=self.part)
        if self.z.range is not None:
            Eq(P.z, self.z, part=self.part)
        return P

    # Create new point shifted from self by a given vector
    # IN: name: name of the new point (optional)
    # IN: vector: shift vector (dx, dy, dz) (default: (0.,0.,0.))
    # OUT: new Point object shifted from self
    def Shift(self, name=None, vector=(0.,0.,0.)):
        """Create new point shifted from self of a given vector."""
        if name is None: name = getName(self.name+'S')
        P = Point(name, part=self.part)
        P.x.v = self.x.v + vector[0]
        P.y.v = self.y.v + vector[1]
        P.z.v = self.z.v + vector[2]
        if self.x.range is not None:
            Eq(P.x, self.x + vector[0], part=self.part)
        if self.y.range is not None:
            Eq(P.y, self.y + vector[1], part=self.part)
        if self.z.range is not None:
            Eq(P.z, self.z + vector[2], part=self.part)
        return P

    # Create new point that is the symmetric of self considering a plane
    # IN: name: name of the new point (optional)
    # IN: plane: symmetry plane ('yz', 'xz', or 'xy') (default: 'xz')
    # IN: center: center point of the plane (default: (0,0,0)), a fixed scalar (not parameter)
    # OUT: new Point object that is the symmetric of self
    def Symm(self, name=None, plane='xz', center=(0,0,0)):
        """Create new point that is the symmetric of self considering a plane."""
        if name is None: name = getName(self.name+'S')
        P = Point(name, part=self.part)
        if plane == 'yz':
            P.x.v = 2*center[0]-self.x.v
            P.y.v = self.y.v
            P.z.v = self.z.v
            if self.x.range is not None:
                Eq(P.x, 2*center[0]-self.x, part=self.part)
            if self.y.range is not None:
                Eq(P.y, +self.y, part=self.part)
            if self.z.range is not None:
                Eq(P.z, +self.z, part=self.part)
        elif plane == 'xz':
            P.x.v = self.x.v
            P.y.v = 2*center[1]-self.y.v
            P.z.v = self.z.v
            if self.x.range is not None:
                Eq(P.x, +self.x, part=self.part)
            if self.y.range is not None:
                Eq(P.y, 2*center[1]-self.y, part=self.part)
            if self.z.range is not None:
                Eq(P.z, +self.z, part=self.part)
        elif plane == 'xy':
            P.x.v = self.x.v
            P.y.v = self.y.v
            P.z.v = 2*center[2]-self.z.v
            if self.x.range is not None:
                Eq(P.x, +self.x, part=self.part)
            if self.y.range is not None:
                Eq(P.y, +self.y, part=self.part)
            if self.z.range is not None:
                Eq(P.z, 2*center[2]-self.z, part=self.part)
        return P

    # Create new point that is the rotation of self considering around axis=(0,0,1)
    # IN: name: name of the new point (optional)
    # IN: center: center of rotation
    # IN: alpha: rotation angle in degrees
    # OUT: new Point object that is the rotation of self
    def Rotate(self, name=None, center=(0,0,0), alpha=90.):
        """Create new point that is the rotation of self."""
        if name is None: name = getName(self.name+'R')
        alphar = numpy.deg2rad(alpha)
        P = Point(name, part=self.part)
        P.x.v = center[0] + (self.x.v - center[0])*numpy.cos(alphar) - (self.y.v - center[1])*numpy.sin(alphar)
        P.y.v = center[1] + (self.x.v - center[0])*numpy.sin(alphar) + (self.y.v - center[1])*numpy.cos(alphar)
        P.z.v = self.z.v
        if self.x.range is not None and self.y.range is not None:
            Eq(P.x, center[0] + (self.x - center[0])*numpy.cos(alphar) - (self.y - center[1])*numpy.sin(alphar), part=self.part)
            Eq(P.y, center[1] + (self.x - center[0])*numpy.sin(alphar) + (self.y - center[1])*numpy.cos(alphar), part=self.part)
        elif self.x.range is not None:
            Eq(P.x, center[0] + (self.x - center[0])*numpy.cos(alphar) - (self.y.v - center[1])*numpy.sin(alphar), part=self.part)
            Eq(P.y, center[1] + (self.x - center[0])*numpy.sin(alphar) + (self.y.v - center[1])*numpy.cos(alphar), part=self.part)
        elif self.y.range is not None:
            Eq(P.x, center[0] + (self.x.v - center[0])*numpy.cos(alphar) - (self.y - center[1])*numpy.sin(alphar), part=self.part)
            Eq(P.y, center[1] + (self.x.v - center[0])*numpy.sin(alphar) + (self.y - center[1])*numpy.cos(alphar), part=self.part)
        return P

Vec3 = Point # alias

#============================================================
class Grid:
    """Define a parametric grid (cartesian)."""

    # Create a parametric cartesian grid
    # IN: name: grid name (optional, auto-generated if None)
    # IN: Xo: origin coordinates (x0, y0, z0) (default: (0.0,0.0,0.0))
    # IN: Xf: final coordinates (xf, yf, zf) (default: (0.0,0.0,0.0))
    # IN: N: number of points in each direction (ni, nj, nk) (default: (2,2,2))
    def __init__(self, name=None, Xo=(0.0,0.0,0.0), Xf=(0.0,0.0,0.0), N=(2,2,2), part=None):
        # name
        if name is not None: self.name = name
        else: self.name = getName("grid")
        # keep
        self.ni = N[0]
        self.nj = N[1]
        self.nk = N[2]
        self.xo = Xo[0]
        self.yo = Xo[1]
        self.zo = Xo[2]
        self.dx = Xf[0]-Xo[0]
        self.dy = Xf[1]-Xo[1]
        self.dz = Xf[2]-Xo[2]
        # parameters
        self.P = [[[Point("%s.P.%d.%d.%d"%(self.name, i,j,k), (self.xo+i*self.dx, self.yo+j*self.dy, self.zo+k*self.dz), part=part) for k in range(self.nk)] for j in range(self.nj)] for i in range(self.ni)]
        # register
        self.part = part
        if part is not None: part.registerGrid(self)

    # Return grid point value at index
    # IN: T: tuple of indices (i, j, k)
    # OUT: tuple (x, y, z) of point coordinates at given index
    def v(self, T):
        """Return grid value."""
        (i,j,k) = T
        return (self.P[i][j][k].x.v, self.P[i][j],[k].y.v, self.P[i][j][k].z.v)

    # Print grid information
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Display information."""
        print(" "*shift, "Grid:", self.name)
        for k in range(self.nk):
            for j in range(self.nj):
                for i in range(self.ni):
                    self.P[i][j][k].print(shift+4)

    # Check if all grid points are in range
    # OUT: 1 if all values are in range, 0 otherwise
    def check(self):
        """Check if grid is in range."""
        for k in range(self.nk):
            for j in range(self.nj):
                for i in range(self.ni):
                    ret = self.P[i][j][k].check()
                    if ret == 0: return 0
        return 1

    # Create new grid that is copied from self
    # IN: name: name of the new grid (optional)
    # OUT: new grid object copied from self
    def Copy(self, name=None):
        """Create new grid copied from self."""
        if name is None: name = getName(self.name+'C')
        grid1 = Grid(name,
                     (self.xo,self.yo,self.zo),
                     (self.xo+self.dx,self.yo+self.dy,self.zo+self.dz),
                     (self.ni,self.nj,self.nk), self.part)
        for k in range(self.nk):
            for j in range(self.nj):
                for i in range(self.ni):
                    grid1.P[i][j][k] = self.P[i][j][k].Copy("%s.P.%d.%d.%d"%(name, i,j,k))
        return grid1

    def Shift(self, name=None, vector=(0.,0.,0.)):
        """Create new grid shifted from self of a given vector."""
        if name is None: name = getName(self.name+'T')
        grid1 = Grid(name,
                     (self.xo+vector[0],self.yo+vector[0],self.zo+vector[0]),
                     (self.xo+self.dx+vector[0],self.yo+self.dx+vector[1],self.zo+self.dx+vector[2]),
                     (self.ni,self.nj,self.nk), self.part)
        for k in range(self.nk):
            for j in range(self.nj):
                for i in range(self.ni):
                    grid1.P[i][j][k] = self.P[i][j][k].Shift("%s.P.%d.%d.%d"%(name, i,j,k), vector)
        return grid1

    def Symm(self, name=None, plane='xz', center=(0,0,0)):
        """Create new grid that is the symmetric of self considering a plane."""
        if name is None: name = getName(self.name+'S')
        x0 = self.xo; y0 = self.yo; z0 = self.zo
        x1 = self.xo+self.dx; y1 = self.yo+self.dy; z1 = self.zo+self.dz
        if plane == 'yz':
            grid1 = Grid(name,
                         (2*center[0]-x1,y0,z0),
                         (2*center[0]-x0,y1,z1),
                         (self.ni,self.nj,self.nk), self.part)
        elif plane == 'xz':
            grid1 = Grid(name,
                         (x0,2*center[1]-y1,z0),
                         (x1,2*center[1]-y0,z1),
                         (self.ni,self.nj,self.nk), self.part)
        elif plane == 'xy':
            grid1 = Grid(name,
                         (x0,y0,2*center[2]-z1),
                         (x1,y1,2*center[2]-z0),
                         (self.ni,self.nj,self.nk), self.part)
        for k in range(self.nk):
            for j in range(self.nj):
                for i in range(self.ni):
                    grid1.P[i][j][k] = self.P[i][j][k].Symm("%s.P.%d.%d.%d"%(name, i,j,k), plane, center)
        return grid1

    def Rotate(self, name=None, center=(0,0,0), alpha=90.):
        if name is None: name = getName(self.name+'R')
        alphar = numpy.deg2rad(alpha)
        x0 = self.xo; y0 = self.yo; z0 = self.zo
        x1 = self.xo+self.dx; y1 = self.yo+self.dy; z1 = self.zo+self.dz
        xo = center[0] + (x0 - center[0])*numpy.cos(alphar) - (y0 - center[1])*numpy.sin(alphar)
        yo = center[1] + (x0 - center[0])*numpy.sin(alphar) + (y0 - center[1])*numpy.cos(alphar)
        zo = z0
        xf = center[0] + (x1 - center[0])*numpy.cos(alphar) - (y1 - center[1])*numpy.sin(alphar)
        yf = center[1] + (x1 - center[0])*numpy.sin(alphar) + (y1 - center[1])*numpy.cos(alphar)
        zf = z1
        grid1 = Grid(name, (xo,yo,zo), (xf,yf,zf),
                     (self.ni,self.nj,self.nk), self.part)
        for k in range(self.nk):
            for j in range(self.nj):
                for i in range(self.ni):
                    grid1.P[i][j][k] = self.P[i][j][k].Rotate("%s.P.%d.%d.%d"%(name, i,j,k), center, alpha)
        return grid1

#============================================================
# Entities (1D, parametric)
#============================================================
class Entity:
    """Define a 1D parametric entity."""

    # Create a 1D parametric entity
    # IN: name: entity name (optional, auto-generated if None)
    # IN: data: dict of entity parameters (Scalars, Points, Vec2, Grids, or numeric values)
    # IN: type: entity type ('line', 'polyline', 'spline1', 'spline2', 'spline3', 'circle',
    # 'arc', 'ellipse', 'superellipse', 'naca4', 'CST')
    # IN: mesh: optional reference mesh for spline3 type
    def __init__(self, name=None, data={}, type=None, mesh=None, part=None):
        # name
        if name is not None: self.name = name
        else:
            if type is not None: self.name = getName(type)
            else: self.name = getName("entity")
        # entity type
        self.type = type
        # optional reference mesh
        self.mesh = mesh
        # parameter interpretation
        self.data = {}; c = 1
        for d in data:
            L = data[d]
            if isinstance(L, list):
                self.data[d] = []
                for P in L:
                    self.data[d].append(interpretParameter__(P, name, c, part))
                    c ++ 1
            elif isinstance(L, tuple):
                self.data[d] = []
                for P in L:
                    self.data[d].append(interpretParameter__(P, name, c, part))
                    c += 1
            else: 
                self.data[d] = interpretParameter__(L, name, c, part)
                c += 1

        # hook on cad
        self.hook = None
        # register
        self.part = part
        if part is not None: part.registerEdge(self)

        # special cases
        if type == "spline3" and data.get("Grid", None) is None and mesh is not None: # create a default grid
            print("creating default grid")
            import Generator
            bbox = Generator.bbox(self.mesh)
            grid1 = Grid(None, bbox[0:3], bbox[3:], N=(2,2,1), part=self.part)
            self.data["Grid"] = grid1

    # Destructor: free CAD hook
    def __del__(self):
        OCC.occ.freeHook(self.hook)

    # Update CAD hook for entity based on entity type and parameters
    def update(self):
        """Update CAD hook for entity."""
        if self.hook is not None: OCC.occ.freeHook(self.hook)
        self.hook = OCC.createEmptyCAD()

        if self.type == "line": # from two parametric points
            OCC._addLine(self.hook, self.data["P1"].v(), self.data["P2"].v())

        elif self.type == "polyline": # from a list of parametric points
            s = len(self.data["Points"])
            n = numpy.zeros((3,s), dtype=numpy.float64)
            for c, p in enumerate(self.data["Points"]): n[:,c] = p.v()
            OCC._addSpline(self.hook, n, 0, 1)

        elif self.type == "spline1": # from a list of parametric control points
            s = len(self.data["Points"])
            n = numpy.zeros((3,s), dtype=numpy.float64)
            for c, p in enumerate(self.data["Points"]): n[:,c] = p.v()
            OCC._addSpline(self.hook, n, 0, 3)

        elif self.type == "spline2": # from a list of approximated points
            s = len(self.data["Points"])
            n = numpy.zeros((3,s), dtype=numpy.float64)
            for c, p in enumerate(self.data["Points"]): n[:,c] = p.v()
            OCC._addSpline(self.hook, n, 1, 3)

        elif self.type == "spline3": # by free form control points + mesh

            # self.data["Grid"] is a Grid, mesh is an array

            # rebuild control points from grid
            import Generator, Transform
            grid = self.data["Grid"]
            ni, nj, nk = grid.ni, grid.nj, grid.nk
            cp = Generator.cart((0,0,0), (1,1,1), (ni,nj,nk))
            cp = Converter.addVars(cp, ['dx','dy','dz'])

            for k in range(nk):
                for j in range(nj):
                    for i in range(ni):
                        ind = i+j*ni+k*ni*nj
                        cp[1][0,ind] = grid.xo + i*grid.dx
                        cp[1][1,ind] = grid.yo + j*grid.dy
                        cp[1][2,ind] = grid.zo + k*grid.dz
                        cp[1][3,ind] = grid.P[i][j][k].x.v - grid.xo - i*grid.dx
                        cp[1][4,ind] = grid.P[i][j][k].y.v - grid.yo - j*grid.dy
                        cp[1][5,ind] = grid.P[i][j][k].z.v - grid.zo - k*grid.dz

            mesh = Transform.freeForm(self.mesh, cp)
            mesh = Transform.deform(mesh, ['dx','dy','dz'])

            # spline from approximated point
            OCC._addSpline(self.hook, mesh[1], 1, 3)

        elif self.type == "circle": # circle
            OCC._addCircle(self.hook, self.data["Center"].v(), (0,0,1), self.data["R"].v, 0)

        elif self.type == "arc": # arc
            OCC._addArc(self.hook, self.data["P1"].v(), self.data["P2"].v(), self.data["P3"].v())

        elif self.type == "ellipse": # ellipse
            OCC._addEllipse(self.hook, self.data["Center"].v(), (0,0,1), self.data["R1"].v, self.data["R2"].v)

        elif self.type == "superellipse": # superellipse
            OCC._addSuperEllipse(self.hook, self.data["Center"].v(), self.data["R1"].v, self.data["R2"].v, self.data["N"].v, self.data["Samples"].v)

        elif self.type == "naca4": # naca 4 digits
            import Geom
            naca = Geom.naca("%01d%01d%02d"%(int(self.data["M"].v),int(self.data["P"].v),int(self.data["e"].v)), N=51, sharpte=True)
            OCC._addSpline(self.hook, naca[1], 1, 3)

        elif self.type == "airfoil": # any airfoil from discrete data base
            import Geom
            airfoil = Geom.airfoil(self.data["type"])
            OCC._addSpline(self.hook, airfoil[1], 1, 3)

        elif self.type == "CST": # CST airfoil
            import Geom, Transform
            # y of trailing edge
            yTeUpper = self.data['yTeUpper']
            yTeLower = self.data['yTeLower']
            # Points must be x regular progressing
            pts = []
            for P in self.data["upperPoints"]: pts.append(P.v())
            pts = Geom.polyline(pts)
            upper = Geom.bezier(pts, N=100)
            C._initVars(upper, '{yu} = {y}*{x}**0.5*(1.0-{x})+{x}*%g'%yTeUpper)
            pts = []
            for P in self.data["lowerPoints"]: pts.append(P.v())
            pts = Geom.polyline(pts)
            lower = Geom.bezier(pts, N=100)
            C._initVars(lower, '{yl} = {y}*{x}**0.5*(1.0-{x})+{x}*%g'%yTeLower)
            m = Transform.join([lower, upper])
            OCC._addSpline(self.hook, m[1], 1, 3)

        else:
            raise(ValueError, "Unknown entity type %s."%self.type)

    # Print entity information
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Display informations."""
        for c, P in enumerate(self.P):
            print(" "*shift, "P:", P.name)
            P.print(shift+4)

    # Export CAD to file
    # IN: fileName: output file name
    # IN: format: file format (default: 'fmt_step')
    def writeCAD(self, fileName, format="fmt_step"):
        """Write CAD to file."""
        if self.hook is None:
            raise ValueError(f"writeCAD: hook is not instantiated yet for {self.name}.")
        OCC.writeCAD(self.hook, fileName, format)

    # Check parameters validity
    # OUT: 1 if all parameters are valid, 0 otherwise
    def check(self):
        """Check entity validity from ranges."""
        for P in self.P:
            ret = P.check()
            if ret == 0: return 0
        return 1

    # Create new entity that is copied from self
    # IN: name: name of the new entity (optional)
    # OUT: new entity object copied from self
    def Copy(self, name=None):
        """Create new entity copied from self."""
        if name is None: name = getName(self.name+'C')
        if self.type == "line":
            P1 = self.data["P1"].Copy()
            P2 = self.data["P2"].Copy()
            return Line(name, P1, P2, self.part)
        elif self.type == "polyline":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Copy())
            return Polyline(name, Points, self.part)
        elif self.type == "spline1":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Copy())
            return Spline1(name, Points, self.part)
        elif self.type == "spline2":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Copy())
            return Spline2(name, Points, self.part)
        elif self.type == "spline3":
            # grid is shared, mesh is shared
            return Spline3(name, self.data["Grid"], self.mesh, self.part)
        elif self.type == "circle":
            C = self.data["Center"].Copy()
            return Circle(name, C, self.data["R"], self.part)
        elif self.type == "ellipse":
            C = self.data["Center"].Copy()
            return Ellipse(name, C, self.data["R1"], self.data["R2"], self.part)
        elif self.type == "superellipse":
            C = self.data["Center"].Copy()
            return SuperEllipse(name, C, self.data["R1"], self.data["R2"], self.data["N"], self.data["Samples"], self.part)
        elif self.type == "arc":
            P1 = self.data["P1"].Copy()
            P2 = self.data["P2"].Copy()
            P3 = self.data["P3"].Copy()
            return Arc(name, P1, P2, P3, self.part)
        elif self.type == "naca4":
            return Naca(name, self.data["M"], self.data["P"], self.data["e"], self.part)
        elif self.type == "airfoil":
            return Airfoil(name, self.data["type"], self.part)
        else:
            raise NotImplementedError('no copy for this entity type.')
        return None

    # Create new entity shifted from self by a given vector
    # IN: name: name of the new entity (optional)
    # IN: vector: shift vector (dx, dy, dz) (default: (0.,0.,0.))
    # OUT: new entity object shifted from self
    def Shift(self, name=None, vector=(0.,0.,0.)):
        """Create new entity shifted from self of a given vector."""
        if name is None: name = getName(self.name+'T')
        if self.type == "line":
            P1 = self.data["P1"].Shift(vector=vector)
            P2 = self.data["P2"].Shift(vector=vector)
            return Line(name, P1, P2, self.part)
        elif self.type == "polyline":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Shift(vector=vector))
            return Polyline(name, Points, self.part)
        elif self.type == "spline1":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Shift(vector=vector))
            return Spline1(name, Points, self.part)
        elif self.type == "spline2":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Shift(vector=vector))
            return Spline2(name, Points, self.part)
        elif self.type == "spline3":
            # grid is shared, mesh is shifted
            import Transform
            mesh = Transform.translate(self.mesh, vector)
            return Spline3(name, self.data["Grid"], mesh, self.part)
        elif self.type == "circle":
            C = self.data["Center"].Shift(vector=vector)
            return Circle(name, C, self.data["R"], self.part)
        elif self.type == "ellipse":
            C = self.data["Center"].Shift(vector=vector)
            return Ellipse(name, C, self.data["R1"], self.data["R2"], self.part)
        elif self.type == "superellipse":
            C = self.data["Center"].Shift(vector=vector)
            return SuperEllipse(name, C, self.data["R1"], self.data["R2"], self.data["N"], self.data["Samples"], self.part)
        elif self.type == "arc":
            P1 = self.data["P1"].Shift(vector=vector)
            P2 = self.data["P2"].Shift(vector=vector)
            P3 = self.data["P3"].Shift(vector=vector)
            return Arc(name, P1, P2, P3, self.part)
        elif self.type == "naca4":
            raise ValueError('naca entity can not be shifted.')
        elif self.type == "airfoil":
            raise ValueError('airfoil entity can not be shifted.')
        else:
            raise NotImplementedError('no shift for this entity type.')
        return None

    # Create new entity that is the symmetric of self considering a plane
    # IN: name: name of the new entity (optional)
    # IN: plane: symmetry plane ('yz', 'xz', or 'xy') (default: 'xz')
    # IN: center: center point of the plane (default: (0,0,0))
    # OUT: new entity object that is the symmetric of self
    def Symm(self, name=None, plane='xz', center=(0,0,0)):
        """Create new entity that is the symmetric of self considering a plane."""
        if name is None: name = getName(self.name+'S')
        if self.type == "line":
            P1 = self.data["P1"].Symm(plane=plane, center=center)
            P2 = self.data["P2"].Symm(plane=plane, center=center)
            return Line(name, P1, P2, self.part)
        elif self.type == "polyline":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Symm(plane=plane, center=center))
            return Polyline(name, Points, self.part)
        elif self.type == "spline1":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Symm(plane=plane, center=center))
            return Spline1(name, Points, self.part)
        elif self.type == "spline2":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Symm(plane=plane, center=center))
            return Spline2(name, Points, self.part)
        elif self.type == "spline3":
            # grid is shared, mesh is symm
            import Transform
            if plane == 'yz':
                mesh = Transform.symmetrize(self.mesh, center, (0,1,0), (0,0,1))
            elif plane == 'xz':
                mesh = Transform.symmetrize(self.mesh, center, (1,0,0), (0,0,1))
            elif plane == 'xy':
                mesh = Transform.symmetrize(self.mesh, center, (1,0,0), (0,1,0))
            return Spline3(name, self.data["Grid"], mesh, self.part)
        elif self.type == "circle":
            C = self.data["Center"].Symm(plane=plane, center=center)
            return Circle(name, C, self.data["R"], self.part)
        elif self.type == "ellipse":
            C = self.data["Center"].Symm(plane=plane, center=center)
            return Ellipse(name, C, self.data["R1"], self.data["R2"], self.part)
        elif self.type == "superellipse":
            C = self.data["Center"].Symm(plane=plane, center=center)
            return SuperEllipse(name, C, self.data["R1"], self.data["R2"], self.data["N"], self.data["Samples"], self.part)
        elif self.type == "arc":
            P1 = self.data["P1"].Symm(plane=plane, center=center)
            P2 = self.data["P2"].Symm(plane=plane, center=center)
            P3 = self.data["P3"].Symm(plane=plane, center=center)
            return Arc(name, P1, P2, P3, self.part)
        elif self.type == "naca4":
            raise ValueError('naca entity can not be symmetrized.')
        elif self.type == "airfoil":
            raise ValueError('airfoil entity can not be symmetrized.')
        else:
            raise NotImplementedError('no symmetrize for this entity type.')
        return None

    # Create new entity that is the rotation of self
    # IN: name: name of the new entity (optional)
    # IN: center: center point of rotation (default: (0,0,0))
    # IN: alpha: angle in degrees
    # OUT: new entity object that is the rotation of self
    def Rotate(self, name=None, center=(0,0,0), alpha=90.):
        """Create new entity that is the rotation of self."""
        if name is None: name = getName(self.name+'R')
        if self.type == "line":
            P1 = self.data["P1"].Rotate(center=center, alpha=alpha)
            P2 = self.data["P2"].Rotate(center=center, alpha=alpha)
            return Line(name, P1, P2, self.part)
        elif self.type == "polyline":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Rotate(center=center, alpha=alpha))
            return Polyline(name, Points, self.part)
        elif self.type == "spline1":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Rotate(center=center, alpha=alpha))
            return Spline1(name, Points, self.part)
        elif self.type == "spline2":
            Points = []
            for P in self.data["Points"]:
                Points.append(P.Rotate(center=center, alpha=alpha))
            return Spline2(name, Points, self.part)
        elif self.type == "spline3":
            # grid is shared, mesh is shifted
            import Transform
            mesh = Transform.rotate(self.mesh, center, (0,0,1), alpha)
            return Spline3(name, self.data["Grid"], mesh, self.part)
        elif self.type == "circle":
            C = self.data["Center"].Rotate(center=center, alpha=alpha)
            return Circle(name, C, self.data["R"], self.part)
        elif self.type == "ellipse":
            C = self.data["Center"].Rotate(center=center, alpha=alpha)
            return Ellipse(name, C, self.data["R1"], self.data["R2"], self.part)
        elif self.type == "superellipse":
            C = self.data["Center"].Rotate(center=center, alpha=alpha)
            return SuperEllipse(name, C, self.data["R1"], self.data["R2"], self.data["N"], self.data["Samples"], self.part)
        elif self.type == "arc":
            P1 = self.data["P1"].Rotate(center=center, alpha=alpha)
            P2 = self.data["P2"].Rotate(center=center, alpha=alpha)
            P3 = self.data["P3"].Rotate(center=center, alpha=alpha)
            return Arc(name, P1, P2, P3, self.part)
        elif self.type == "naca4":
            raise ValueError('naca entity can not be rotated.')
        elif self.type == "airfoil":
            raise ValueError('airfoil entity can not be rotated.')
        else:
            raise NotImplementedError('no rotate for this entity type.')
        return None

#============================================================
# line from two parametric points
def Line(name=None, P1=(0.,0.,0.), P2=(0.,0.,0.), part=None):
    """Define a parametric line."""
    return Entity(name, data={"P1": P1, "P2": P2}, type="line", part=part)

# polyline from list of parametric points
def Polyline(name=None, Points=[], part=None):
    """Define a parametric polyline."""
    return Entity(name, data={"Points": Points}, type="polyline", part=part)

# spline from parametric control points
def Spline1(name=None, CPs=[], part=None):
    """Define a parametric spline from control points."""
    return Entity(name, data={"Points": CPs}, type="spline1", part=part)

# spline from parametric approximated points
def Spline2(name=None, Ps=[], part=None):
    """Define parametric spline from approcmiated points."""
    return Entity(name, data={"Points": Ps}, type="spline2", part=part)

# spline from parametric grid
def Spline3(name=None, PGrid=None, mesh=None, part=None):
    """Define parametric spline from grid."""
    return Entity(name, data={"Grid": PGrid}, mesh=mesh, type="spline3", part=part)

# circle from parametric center and radius
def Circle(name=None, C=(0.,0.,0.), R=1., part=None):
    """Define parametric circle."""
    return Entity(name, data={"Center": C, "R": R}, type="circle", part=part)

# ellipse from parametric center and R1, R2
def Ellipse(name=None, C=(0.,0.,0.), R1=1., R2=1., part=None):
    """Define parametric ellipse."""
    return Entity(name, data={"Center": C, "R1": R1, "R2": R2}, type="ellipse", part=part)

# superellipse from parametric center C and R1, R2
def SuperEllipse(name=None, C=(0.,0.,0.), R1=1., R2=1., N=4, samples=36, part=None):
    """Define parametric super ellipse."""
    return Entity(name, data={"Center": C, "R1": R1, "R2": R2, "N": N, "Samples": samples}, type="superellipse", part=part)

# arc from 3 parametric points P1, P2, P3
def Arc(name=None, P1=(0.,0.,0.), P2=(0.,0.,0.), P3=(0.,0.,0.), part=None):
    """"Define parametric arc."""
    return Entity(name, data={"P1": P1, "P2": P2, "P3": P3}, type="arc", part=part)

# naca from parametric 4 digits
def Naca(name=None, M=0., P=0., e=12., part=None):
    """Define parametric NACA profile."""
    return Entity(name, data={"M": M, "P": P, "e": e}, type="naca4", part=part)

# airfoil of any type (not parametric)
def Airfoil(name=None, type='ONERA/ONERAOA213AIRFOIL', part=None):
    """Define non parametric airfoil."""
    return Entity(name, data={"type": type}, type="airfoil", part=part)

# CST airfoil from points
def CST(name=None, upperPoints=[], lowerPoints=[], part=None):
    """Define parametric CST airfoil."""
    return Entity(name, data={"upperPoints": upperPoints, "lowerPoints": lowerPoints}, type="CST", part=part)

#============================================================
class Sketch():
    """Define a parametric sketch from a list of entities."""

    # Create a parametric sketch from a list of entities
    # IN: name: sketch name (optional, auto-generated if None)
    # IN: listEntities: list of Entity objects to include in the sketch
    # IN: data: sketch additional data
    # IN: h: meshing parameters tuple (hmin, hmax, hausd) (optional)
    # IN: bctype: type of BC if this sketch is used as a BC in a solver
    # IN: bcdata: data associated with BC
    def __init__(self, name=None, listEntities=[],
                 data={}, h=None, bctype=None, bcdata=None, part=None):
        # name
        if name is not None: self.name = name
        else: self.name = getName("sketch")
        # dependant entities
        self.entities = listEntities
        # type
        self.type = "sketch"
        # optional data (not interpreted for now)
        self.data = data
        # hook
        self.hook = None
        # global positioning
        self.transforms = []
        # register
        self.part = part
        if part is not None: part.registerSketch(self)
        # meshing: (hmin,hmax,hausd)
        self.h = None
        if h is not None: self.h = h
        # meshing: list of distribs for each entity
        self.distribs = None
        # reference mesh for Dmesh
        self.refMesh = None # arrays
        self.RefMesh = None # zone list (pytree)
        # BC data
        self.bctype = bctype
        self.bcdata = {} if bcdata is None else bcdata

    # Add an entity to sketch
    # IN: entity: Entity object to add
    def add(self, entity):
        """Add an entity to sketch."""
        self.entities.append(entity)

    def Copy(self, name=None, withTransforms=False):
        """Copy a sketch, return a new sketch."""
        if name is None: name = getName(self.name+'C')
        entities = []
        for e in self.entities:
            entities.append(e.Copy())
        S = Sketch(name, entities, data=self.data, h=self.h, part=self.part)
        if withTransforms:
            for t in self.transforms:
                S.transforms.append(t.Copy(name, self.part))
        return S

    def shift(self, vector=(0.,0.,0.)):
        """Shift sketch of vector."""
        self.transforms.append(Transform(self.name, self.part, position=vector))

    def rotate(self, center=(0,0,0), alpha=90.):
        """Rotate sketch."""
        self.transforms.append(Transform(self.name, self.part, rotCenter=center, rotAxis=(0,0,1), rotAngle=alpha))

    def scale(self, center=(0,0,0), factor=1.):
        """Scale sketch."""
        self.transforms.append(Transform(self.name, self.part, scaleCenter=center, scaleFactor=factor))

    def reverse(self):
        """Reverse sketch."""
        self.transforms.append(Transform(self.name, self.part, reverse=True))

    def set(self, position=None,
            rotCenter=None, rotAxis=None, rotAngle=None,
            scaleCenter=None, scaleFactor=None, reverse=False,
            bctype=None, bcdata=None):
        """Generic rigid transform sketch."""
        self.transforms.append(Transform(self.name, self.part, position=position,
                                         rotCenter=rotCenter, rotAxis=rotAxis, rotAngle=rotAngle,
                                         scaleCenter=scaleCenter, scaleFactor=scaleFactor,
                                         reverse=reverse))
        if bctype is not None: self.bctype = bctype
        if bcdata is not None: self.bcdata = bcdata

    # Update CAD hook from parameters
    def update(self):
        """Update CAD hook."""
        if self.hook is not None: OCC.occ.freeHook(self.hook)
        if 'hook' in self.data and self.data['hook'] is not None: # external hook
            self.hook = OCC.mergeCAD([self.data['hook']]) # used to copy hook
        else: # from entities
            self.hook = OCC.createEmptyCAD('sketch.step')
            hooks = []
            for e in self.entities:
                if e.hook is None:
                    print("sketch.update: %s has null hook."%e.name)
                else: hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
        # global positionning
        for t in self.transforms: t.update(self.hook)

    # Check if parameters are valid
    # OUT: 0 if all parameters are valid, 1 if any parameter is invalid
    def check(self):
        """Check parameters validity."""
        for e in self.entities:
            ret = e.check()
            if ret == 1: return 1
        return 0

    # Print sketch information
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Print informations."""
        for e in self.entities:
            print(" "*shift, "Entity:", e.name)
            e.print(shift+4)
        for e in [self.position, self.rotCenter, self.rotAxis, self.rotAngle]:
            print(" "*shift, e.name)
            e.print(shift+4)

    # Export CAD to file
    # IN: fileName: output file name
    # IN: format: file format (default: 'fmt_step')
    def writeCAD(self, fileName, format="fmt_step"):
        """Write CAD to file."""
        if self.hook is None:
            raise ValueError("writeCAD: hook is not instantiated yet.")
        OCC.writeCAD(self.hook, fileName, format)

    # write 3 views images
    def writeImages(self):
        """Write 3 images, one for each view (front, right, top)."""
        m = self.Mesh(method=0)
        writeImages__(m)

    # Mesh sketch, return arrays
    # IN: method: meshing method (default: 1, unused)
    # OUT: list of meshed edge arrays
    def mesh(self, method=1):
        """Mesh edges."""
        if self.hook is None: return []
        self.h = getH(self.h, self.hook)
        if self.distribs is not None:
            edges = []
            for c, e in enumerate(self.distrib):
                e = OCC.occ.meshOneEdge(self.hook, c+1, -1, -1, -1, -1, e)
            edges.append(e)
        else:
            edges = OCC.meshAllEdges(self.hook, self.h[0], self.h[1], self.h[2], -1)
        return edges

    # Mesh sketch, return zones
    # IN: method: meshing method (default: 1, unused)
    # OUT: list of meshed edges as zone nodes
    def Mesh(self, method=1):
        """Mesh edges."""
        edges = self.mesh()
        out = []
        for c, e in enumerate(edges):
            z = Internal.createZoneNode('%s%03d'%(self.name, c+1), e, [],
                                        Internal.__GridCoordinates__,
                                        Internal.__FlowSolutionNodes__,
                                        Internal.__FlowSolutionCenters__)
            out.append(z)
        return out

    # Mesh sketch (arrays) and store as reference
    # OUT: reference meshed edge arrays
    def meshAsReference(self):
        """Mesh and store mesh as reference."""
        self.refMesh = self.mesh()
        return self.refMesh

    # Mesh sketch (zones) and store as reference
    # OUT: reference meshed edge as zone nodes
    def MeshAsReference(self):
        """Mesh and store mesh as reference."""
        self.RefMesh = self.Mesh()
        return self.RefMesh

    # Compute a rmesh identically to a reference mesh that is topologically
    # equivalent (same names). Copy distributions, return arrays, remesh on CAD.
    # IN: refEdges: reference edge arrays to copy distributions from
    # OUT: new edge arrays with same distributions on current CAD
    def rmesh(self, refEdges):
        """Generate a mesh with same distributions as refEdges but on current CAD (array)."""
        import Geom
        s = Geom.getCurvilinearAbscissa(refEdges)
        for c, e in enumerate(refEdges):
            e = Converter.rmVars(e, ['u'])
            refEdges[c] = Converter.addVars([e, s[c]])
        out = []
        for c, e in enumerate(refEdges):
            e = OCC.occ.meshOneEdge(self.hook, c+1, -1, -1, -1, -1, e)
            out.append(e)
        return out

    # Compute a rmesh identically to reference mesh that is topologically
    # equivalent (same names). Copy distributions, return zones (pyTree)
    # IN: RefEdges: reference zone nodes to copy distributions from
    # OUT: new zone nodes with same distributions on current CAD
    def Rmesh(self, RefEdges):
        """Generate a mesh with same distributions as refEdges but on current CAD (pyTree)."""
        arrays = C.getAllFields(RefEdges, 'nodes', api=3)
        edges = self.rmesh(arrays)
        out = []
        for c, e in enumerate(edges):
            z = Internal.createZoneNode('%s%03d'%(self.name, c+1), e, [],
                                        Internal.__GridCoordinates__,
                                        Internal.__FlowSolutionNodes__,
                                        Internal.__FlowSolutionCenters__)
            out.append(z)
        return out

    # Remesh using reference mesh distributions (arrays)
    # OUT: remeshed edge arrays
    def dmesh(self):
        """Remesh using reference mesh distributions."""
        return self.rmesh(self.refMesh)

    # Remesh using reference mesh distributions (zones)
    # OUT: remeshed edge as zone nodes
    def Dmesh(self):
        """Remesh using reference mesh distributions."""
        return self.Rmesh(self.RefMesh)

#============================================================
class Surface():
    """Define a parametric surface."""

    # Create a parametric surface
    # IN: name: surface name (optional, auto-generated if None)
    # IN: listSketches: list of Sketch objects (required for loft, revolve, fill types)
    # IN: listSketches2: list of optional guide sketches (for loft type)
    # IN: listSurfaces: list of Surface objects (required for merge, union, inter, sub types)
    # IN: listSurfaces2: list of optional surfaces (for boolean operations)
    # IN: data: dictionary of additional parameters (e.g., center, axis, angle, continuity, close)
    # IN: h: meshing parameters tuple (hmin, hmax, hausd) (optional)
    # IN: type: surface type ('loft', 'loftSet', 'revolve', 'merge', 'fill', 'mergeEdges', 'union', 'inter', 'sub', 'sphere')
    # IN: bctype: type of BC if this surface is used as a BC in a solver
    # IN: bcdata: data associated with BC
    def __init__(self, name=None,
                 listSketches=[], listSketches2=[],
                 listSurfaces=[], listSurfaces2=[],
                 data={}, h=None, type="loft",
                 bctype=None, bcdata=None,
                 part=None):
        # name
        if name is not None: self.name = name
        else: self.name = getName("surface")
        # type
        self.type = type
        # dependant sketches
        self.sketches = listSketches
        # optional sketches
        self.sketches2 = listSketches2
        # dependant surfaces
        self.surfaces = listSurfaces
        # optional surfaces
        self.surfaces2 = listSurfaces2
        # optional data
        self.P = []
        self.data = {}; c = 1
        for n in data:
            P = data[n]
            if isinstance(P, Scalar):
                self.data[n] = P
                self.P.append(P)
            elif isinstance(P, float):
                self.data[n] = Scalar(name+'.P%d'%c, P, part=part)
                self.P.append(self.data[n])
            elif isinstance(P, int):
                self.data[n] = Scalar(name+'.P%d'%c, P, part=part)
                self.P.append(self.data[n])
            elif isinstance(P, tuple) and len(P) == 3:
                self.data[n] = Point(name+'.P%d'%c, P, part=part)
                self.P.append(self.data[n])
            elif isinstance(P, Point):
                self.data[n] = P
                self.P.append(P)
            elif isinstance(P, tuple) and len(P) == 2:
                self.data[n] = Vec2(name+'.P%d'%c, P, part=part)
                self.P.append(self.data[n])
            elif isinstance(P, Vec2):
                self.data[n] = P
                self.P.append(P)
            elif isinstance(P, Grid):
                self.data[n] = P
                self.P.append(P)
            else:
                self.data[n] = P
            c += 1
        # hook
        self.hook = None
        # global position
        self.transforms = []
        # register
        self.part = part
        if part is not None: part.registerSurface(self)
        # meshing: (hmin,hmax,hausd). supersedes sketch settings.
        self.h = None
        if h is not None: self.h = h
        # reference mesh for Dmesh
        self.RefMesh = None # mesh (pytree)
        self.RefMeshUV = None # mesh in uv space (pytree)
        self.RefMeshUV2 = None # mesh in uv for deformation
        self.refEdges = None # edges of ref mesh (arrays)
        self.inds = None # indices of borders in refMesh BC
        self.inds2 = None # indices of borders in refMesh BC with kplane
        self.DefTree = None # def tree (pytree)
        # BC data
        self.bctype = bctype
        self.bcdata = {} if bcdata is None else bcdata

    # Add a sketch to the surface definition
    # IN: sketch: Sketch object to add
    def add(self, sketch):
        """Add a sketch to the surface definition."""
        self.sketches.append(sketch)

    def Copy(self, name=None):
        """Copy a surface, return a new surface."""
        if name is None: name = getName(self.name+'C')
        listSketches = []
        for s in self.sketches:
            listSketches.append(s.Copy(withTransform=True))
        listSketches2 = []
        for s in self.sketches2:
            listSketches2.append(s.Copy(withTransform=True))
        listSurfaces = []
        for s in self.surfaces:
            listSurfaces.append(s.Copy())
        listSurfaces2 = []
        for s in self.surfaces2:
            listSurfaces2.append(s.Copy())
        S = Surface(name, listSketches, listSketches2,
                    listSurfaces, listSurfaces2, data=self.data,
                    h=self.h, type=self.type, part=self.part)
        return S

    def shift(self, vector=(0.,0.,0.)):
        """Shift surface of vector."""
        self.transforms.append(Transform(self.name, self.part, position=vector))

    def rotate(self, center=(0,0,0), alpha=90.):
        """Rotate surface."""
        self.transforms.append(Transform(self.name, self.part, rotCenter=center, rotAxis=(0,0,1), rotAngle=alpha))

    def scale(self, center=(0,0,0), factor=1.):
        """Scale surface."""
        self.transforms.append(Transform(self.name, self.part, scaleCenter=center, scaleFactor=factor))

    def reverse(self):
        """Reverse surface."""
        self.transforms.append(Transform(self.name, self.part, reverse=True))

    def set(self, position=None,
            rotCenter=None, rotAxis=None, rotAngle=None,
            scaleCenter=None, scaleFactor=None, reverse=False,
            bctype=None, bcdata=None):
        """Generic rigid transform surface."""
        self.transforms.append(Transform(self.name, self.part, position=position,
                                         rotCenter=rotCenter, rotAxis=rotAxis, rotAngle=rotAngle,
                                         scaleCenter=scaleCenter, scaleFactor=scaleFactor,
                                         reverse=reverse))
        if bctype is not None: self.bctype = bctype
        if bcdata is not None: self.bcdata = bcdata

    # Update CAD from parameters based on surface type
    def update(self):
        """Update CAD hook from parameters."""
        if self.hook is not None: OCC.occ.freeHook(self.hook)
        self.hook = OCC.createEmptyCAD('surface.step')

        if self.type == "loft2": # by lofting
            hooks = []
            for e in self.sketches: hooks.append(e.hook)
            n1 = len(self.sketches)
            edgeList = [i for i in range(1, n1+1)]
            # optional guides
            for e in self.sketches2: hooks.append(e.hook)
            n2 = n1 + len(self.sketches2)
            guideList = [i for i in range(n1+1, n2+1)]
            self.hook = OCC.mergeCAD(hooks)
            OCC._loft(self.hook, edgeList, guideList)
            if 'close' in self.data and self.data['close'].v:
                h0 = hooks[0]; h1 = hooks[-1]
                OCC._fillHole(h0, [1], [], 0)
                OCC._fillHole(h1, [1], [], 0)
                self.hook = OCC.mergeCAD([h0,self.hook,h1])

        elif self.type == "loft3": # by lofting
            hooks = []
            for e in self.sketches: hooks.append(e.hook)

            # check sketches consistency
            ns = len(self.sketches)
            ne = -1
            for n in range(ns): # for all sketches
                ne1 = OCC.getNbEdges(hooks[n]) # suppose all the same for all sketches
                if ne == -1: ne = ne1
                elif ne != ne1:
                    raise ValueError('loft: the number of edges in sketches must be the same.')
            n1 = ne*ns

            # optional guides
            for e in self.sketches2: hooks.append(e.hook)
            n2 = n1 + len(self.sketches2)
            guideList = [i for i in range(n1+1, n2+1)]

            # build loft
            out = []
            for e in range(ne):
                h = OCC.mergeCAD(hooks)
                edgeList = [i for i in range(e+1, n1+1, ne)]
                OCC._loft(h, edgeList, guideList)
                out.append(h)
            self.hook = OCC.mergeCAD(out)

            if 'close' in self.data and self.data['close'].v:
                h0 = hooks[0]; h1 = hooks[-1]
                edgeList0 = [i for i in range(1, OCC.getNbEdges(h0)+1)]
                edgeList1 = [i for i in range(1, OCC.getNbEdges(h1)+1)]
                OCC._fillHole(h0, edgeList0, [], 0)
                OCC._reverse(h0)
                OCC._fillHole(h1, edgeList1, [], 0)
                self.hook = OCC.mergeCAD([h0,self.hook,h1])
            OCC._sewing(self.hook)

        elif self.type == "loft": # by lofting between isomorphe sketches (gordon)
            hooks = []
            for e in self.sketches: hooks.append(e.hook)

            # check sketches consistency
            ns = len(self.sketches)
            ne = -1
            for n in range(ns): # for all sketches
                ne1 = OCC.getNbEdges(hooks[n]) # suppose all the same for all sketches
                if ne == -1: ne = ne1
                elif ne != ne1:
                    raise ValueError('loft: the number of edges in sketches must be the same.')
            n1 = ne*ns

            # build loft
            import Geom
            if 'degree' in self.data: degree = self.data['degree'].v
            else: degree = 3
            out = []
            for e in range(ne):
                ghook = OCC.createEmptyCAD()
                p0 = []; p1 = []; pm = []
                for s in range(ns): # nbre de sketches
                    p = OCC.getEdgeVertices(hooks[s], [e+1])
                    p0.append(p[0][0])
                    p1.append(p[0][1])
                    pm.append(p[0][2])

                points0 = Geom.polyline(p0)
                points1 = Geom.polyline(p1)
                pointsm = Geom.polyline(pm)
                OCC._addSpline(ghook, points0[1], method=1, degree=degree)
                OCC._addSpline(ghook, points1[1], method=1, degree=degree)
                OCC._addSpline(ghook, pointsm[1], method=1, degree=degree)

                h = OCC.mergeCAD(hooks+[ghook])
                edgeList = [i for i in range(e+1, n1+1, ne)]
                guideList = [i for i in range(n1+1, n1+4)]
                #OCC.writeCAD(h, 'debug.step')
                OCC._loft(h, edgeList, guideList) # gordon
                out.append(h)
            self.hook = OCC.mergeCAD(out)

            if 'close' in self.data and self.data['close'].v:
                h0 = hooks[0]; h1 = hooks[-1]
                edgeList0 = [i for i in range(1, OCC.getNbEdges(h0)+1)]
                edgeList1 = [i for i in range(1, OCC.getNbEdges(h1)+1)]
                OCC._fillHole(h0, edgeList0, [], 0)
                OCC._reverse(h0)
                OCC._fillHole(h1, edgeList1, [], 0)
                self.hook = OCC.mergeCAD([h0,self.hook,h1])
            if 'sewingTol' in self.data: tol = self.data['sewingTol'].v
            else: tol = 1.e-3
            OCC._sewing(self.hook, tol) # greater error beacause of gordon

        elif self.type == "loftSet": # by lofting linearly between sketches
            hooks = []
            for e in self.sketches:
                hooks.append(e.hook)
            ns = len(self.sketches)
            out = []
            for i in range(1,ns):
                profiles = []
                h0 = hooks[i-1]
                ne0 = OCC.getNbEdges(h0)
                profiles.append([i for i in range(1,ne0+1)])
                h1 = hooks[i]
                ne1 = OCC.getNbEdges(h1)
                profiles.append([i for i in range(ne0+1,ne0+ne1+1)])
                hook = OCC.mergeCAD([h0,h1])
                OCC._loft(hook, profiles, [])
                out.append(hook)
            if len(out) > 1:
                self.hook = OCC.mergeCAD(out)
            else: self.hook = out[0]
            if 'close' in self.data and self.data['close'].v:
                h0 = hooks[0]; h1 = hooks[-1]
                ne0 = OCC.getNbEdges(h0)
                ne1 = OCC.getNbEdges(h1)
                OCC._fillHole(h0, [i+1 for i in range(ne0)], [], 0)
                OCC._fillHole(h1, [i+1 for i in range(ne1)], [], 0)
                self.hook = OCC.mergeCAD([h0,self.hook,h1])
            if 'sewingTol' in self.data: tol = self.data['sewingTol'].v
            else: tol = 1.e-6
            OCC._sewing(self.hook, tol)

        elif self.type == "revolve": # by revolving sketches
            hooks = []
            for e in self.sketches: hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
            nedges = OCC.getNbEdges(self.hook)
            edgeList = [i for i in range(1, nedges+1)]
            OCC._revolve(self.hook, edgeList, self.data['center'].v(), self.data['axis'].v(), self.data['angle'].v)

        elif self.type == "merge": # by merging surfaces
            hooks = []
            for e in self.surfaces: hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
            if 'sewingTol' in self.data:
                tol = self.data['sewingTol'].v
                if tol > 0.: OCC._sewing(self.hook, tol)

        elif self.type == "fill": # by filling sketch
            hooks = []
            for e in self.sketches: hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
            nedges = OCC.getNbEdges(self.hook)
            edgeList = [i for i in range(1, nedges+1)]
            OCC._fillHole(self.hook, edgeList, [], self.data['continuity'].v)
            if self.data['reverse'] == 1: OCC._reverse(self.hook)

        elif self.type == "mergeEdges": # for debug
            hooks = []
            for e in self.sketches: hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)

        elif self.type == "union": # by boolean union
            hooks = []; n1 = 0; n2 = 0
            for e in self.surfaces:
                n1 += OCC.getNbFaces(e.hook)
                hooks.append(e.hook)
            for e in self.surfaces2:
                n2 += OCC.getNbFaces(e.hook)
                hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
            if 'rev1' in self.data: rev1 = self.data['rev1'].v
            else: rev1 = 0
            if 'rev2' in self.data: rev2 = self.data['rev2'].v
            else: rev2 = 0
            OCC._boolean(self.hook, [i for i in range(1,n1+1)], [i for i in range(n1+1,n1+n2+1)], 0, rev1, rev2)

        elif self.type == "inter": # by boolean intersection
            hooks = []; n1 = 0; n2 = 0
            for e in self.surfaces:
                n1 += OCC.getNbFaces(e.hook)
                hooks.append(e.hook)
            for e in self.surfaces2:
                n2 += OCC.getNbFaces(e.hook)
                hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
            if 'rev1' in self.data: rev1 = self.data['rev1'].v
            else: rev1 = 0
            if 'rev2' in self.data: rev2 = self.data['rev2'].v
            else: rev2 = 0
            OCC._boolean(self.hook, [i for i in range(1,n1+1)], [i for i in range(n1+1,n1+n2+1)], 2, rev1, rev2)

        elif self.type == "sub": # by boolean substraction
            hooks = []; n1 = 0; n2 = 0
            for e in self.surfaces:
                n1 += OCC.getNbFaces(e.hook)
                hooks.append(e.hook)
            for e in self.surfaces2:
                n2 += OCC.getNbFaces(e.hook)
                hooks.append(e.hook)
            self.hook = OCC.mergeCAD(hooks)
            if 'rev1' in self.data: rev1 = self.data['rev1'].v
            else: rev1 = 0
            if 'rev2' in self.data: rev2 = self.data['rev2'].v
            else: rev2 = 0
            OCC._boolean(self.hook, [i for i in range(1,n1+1)], [i for i in range(n1+1,n1+n2+1)], 1, rev1, rev2)

        elif self.type == "sphere":
            self.hook = OCC.createEmptyCAD()
            OCC._addSphere(self.hook, self.data['center'].v(), self.data['radius'].v, name=self.name)

        elif self.type == "addFillet":
            ne = OCC.getNbEdges(self.hook)
            edges = [x for x in range(1,ne+1)]
            OCC._addFillet(self.hook, edges, self.data['radius'].v())

        elif self.type == "sweep":
            hooks = []; n1 = 0; n2 = 0
            for e in self.sketches: # the drived sketch
                hooks.append(e.hook)
                n1 += OCC.getNbEdges(e.hook)
            for e in self.sketches2: # guide paths
                hooks.append(e.hook)
                n2 += OCC.getNbEdges(e.hook)
            profiles = [i+1 for i in range(0, n1)]
            paths = [i+1 for i in range(n1,n1+n2)]
            self.hook = OCC.mergeCAD(hooks)
            OCC._sweep(self.hook, profiles, paths)
            if 'close' in self.data and self.data['close'].v:
                h0 = hooks[0]; n0 = OCC.getNbEdges(h0)
                edgeList0 = [i+1 for i in range(0, n0)]
                OCC._fillHole(h0, edgeList0, [], 0)
                #nbEdges = OCC.getNbEdges(self.hook)
                #edgeList1 = [i+1 for i in range(nbEdges-n0,nbEdges)]
                #OCC._fillHole(self.hook, edgeList1, [], 0)
                #self.hook = OCC.mergeCAD([h0,self.hook])
                OCC._sewing(self.hook)

        elif self.type == "fromcad": # from an external hook
            self.hook = OCC.mergeCAD([self.data['hook']]) # used to copy hook

        # global positionning
        for t in self.transforms: t.update(self.hook)

    # Print surface information
    # IN: shift: number of blank characters left to print (default: 0)
    def print(self, shift=0):
        """Print surface information."""
        for e in self.sketches:
            print(" "*shift, "Sketch:", e.name)
            e.print(shift+4)
        for e in self.P:
            print(" "*shift, "P:", e.name)
            e.print(shift+4)

    # Export CAD to file
    # IN: fileName: output file name
    # IN: format: file format (default: 'fmt_step')
    def writeCAD(self, fileName, format="fmt_step"):
        """Export to CAD file."""
        if self.hook is None:
            raise ValueError("writeCAD: hook is not instantiated yet.")
        OCC.writeCAD(self.hook, fileName, format)

    # write 3 views images
    def writeImages(self):
        """Write 3 images, one for each view (front, right, top)."""
        m = self.Mesh(method=0)
        writeImages__(m)

    # Mesh surface, return arrays
    # IN: close: whether to close the mesh (default: True)
    # IN: method: meshing method (default: 1)
    # OUT: list of meshed face arrays
    def mesh(self, close=True, method=1):
        """Mesh surface."""
        if self.hook is None: return []
        self.h = getH(self.h, self.hook)
        (hmin,hmax,hausd) = self.h
        if method == 1: # isotropic hmin,hmax,hausd
            edges = OCC.meshAllEdges(self.hook, hmin, hmax, hausd, -1)
            nbFaces = OCC.getNbFaces(self.hook)
            faceList = range(1, nbFaces+1)
            if hausd < 0: hList = [(hmax,hmax,hausd)]*len(faceList)
            else: hList = [(hmin,hmax,hausd)]*len(faceList)
            faces = OCC.meshAllFacesTri(self.hook, edges, True, faceList, hList, close)
        else: # anisotropic only hausd
            edges, faces = OCC.meshAllOCC(self.hook, hausd, 5.)
        return faces

    # Mesh surface, return zones
    # IN: close: whether to close the mesh (default: True)
    # IN: method: meshing method (default: 1)
    # OUT: list of meshed face zone nodes
    def Mesh(self, close=True, method=1):
        """Mesh surface."""
        faces = self.mesh(close, method)
        out = []
        for c, e in enumerate(faces):
            z = Internal.createZoneNode('%s%03d'%(self.name, c+1), e, [],
                                        Internal.__GridCoordinates__,
                                        Internal.__FlowSolutionNodes__,
                                        Internal.__FlowSolutionCenters__)
            out.append(z)
        return out

    # Mesh surface and store the mesh for future Dmesh
    # OUT: reference mesh zone nodes with additional UV coordinates and deformation tree
    def MeshAsReference(self):
        """Mesh surface and store the mesh for future Dmesh."""
        import Transform.PyTree as T
        import Transform
        import Post.PyTree as P

        # keep ref edges in x,y
        self.h = getH(self.h, self.hook)
        (hmin,hmax,hausd) = self.h
        dedges = OCC.meshAllEdges(self.hook, hmin, hmax, hausd, -1)
        self.refEdges = dedges

        # build refMesh in x,y (not closed)
        self.RefMesh = self.Mesh(close=False, method=1)

        # save refMesh in UV
        self.RefMeshUV = Internal.copyRef(self.RefMesh)

        self.inds = []
        self.inds2 = []
        self.inds = {}
        self.inds2 = {}
        self.wires = {}
        self.dx1 = {}
        self.dy1 = {}
        self.dz1 = {}
        zones = Internal.getZones(self.RefMeshUV)
        for i, z in enumerate(zones): # for each face

            # init inds
            self.inds[i+1] = []
            self.inds2[i+1] = []
            self.wires[i+1] = []

            # mesh each edges
            wires = OCC.occ.meshEdgesOfFace(self.hook, i+1, dedges)
            # switch edge to u,v
            for loops in wires:
                for w in loops:
                    w[1][0,:] = w[1][3,:]
                    w[1][1,:] = w[1][4,:]
                    w[1][2,:] = 0.
            self.wires[i+1] = wires

            # switch z to uv
            pu = Internal.getNodeFromName2(z, 'u')
            pv = Internal.getNodeFromName2(z, 'v')

            px = Internal.copyNode(pu)
            py = Internal.copyNode(pv)
            pz = Internal.copyNode(pv)
            pz[1][:] = 0.

            Internal.getNodeFromName2(z, 'CoordinateX')[1] = px[1]
            Internal.getNodeFromName2(z, 'CoordinateY')[1] = py[1]
            Internal.getNodeFromName2(z, 'CoordinateZ')[1] = pz[1]

            C._convertArray2NGon(z, recoverBC=False)
            p = P.exteriorFaces(z)
            C._addBC2Zone(z, 'wall', 'BCWall', subzone=p)
            Internal.getNodeFromType2(z, 'BC_t')[0] = 'wall'
            T._addkplane(z)
            T._contract(z, (0,0,0), (1,0,0), (0,1,0), 0.1)

            # identify edges in bc
            bc = C.extractBCOfType(z, "BCWall", reorder=False)[0]
            xc = Internal.getNodeFromName2(bc, "CoordinateX")
            self.dx1[i+1] = numpy.empty((xc[1].size), dtype=numpy.float64)
            self.dy1[i+1] = numpy.empty((xc[1].size), dtype=numpy.float64)
            self.dz1[i+1] = numpy.empty((xc[1].size), dtype=numpy.float64)
            a = C.getAllFields(bc, 'nodes', api=3)[0]
            hook = Converter.createHook(a, function='nodes')
            for loops in wires:
                out = []
                for w in loops:
                    nodes = Converter.identifyNodes(hook, w)
                    out.append(nodes)
                self.inds[i+1].append(out)
            for loops in wires:
                out = []
                for w in loops:
                    w = Transform.translate(w, (0,0,0.1))
                    nodes = Converter.identifyNodes(hook, w)
                    out.append(nodes)
                self.inds2[i+1].append(out)
            Converter.freeHook(hook)
        self.RefMeshUV2 = zones

        # complete refmesh with gridinit containing initial UV
        zones = Internal.getZones(self.RefMesh)
        for z in zones:
            gridInit = Internal.getNodeFromName1(z, 'GridCoordinates#Init')
            if not gridInit:
                gridInit = Internal.createNode('GridCoordinates#Init', 'GridCoordinates_t', parent=z)
            cont = Internal.getNodeFromName1(z, Internal.__FlowSolutionNodes__)
            pu = Internal.getNodeFromName1(cont, 'u')
            pv = Internal.getNodeFromName1(cont, 'v')
            px = Internal.copyNode(pu)
            px[0] = 'CoordinateX'
            py = Internal.copyNode(pv)
            py[0] = 'CoordinateY'
            pz = Internal.copyNode(pv)
            pz[0] = 'CoordinateZ'
            pz[1].ravel('k')[:] = 0.
            gridInit[2] = [px,py,pz]

        # build defTree
        import Ael.Quantum as KDG
        DeformationArgs={
            "Approach"          :  "Quaternions",
            "Epsilon"           :  0.15,
            "Leafsize"          :  8,
            "OmpAllInOne"       :  True,
            "Ndivision"         :  100,
            "NullDisplacements" :  "Weighted",
            "Smoothing"         :  False,
            "printLevel"        :  0 }
        self.DefTree = {}
        for i, z in enumerate(self.RefMeshUV2):
            self.DefTree[i+1] = KDG.KeDefGrid(z, **DeformationArgs)
            self.DefTree[i+1].set_Amplitude(1.)

        return self.RefMesh

    # Mesh by deformation using stored reference mesh
    # OUT: deformed mesh zone nodes
    def Dmesh(self):
        """Mesh by deformation."""
        # build new edges in x,y
        nedges = []
        import Geom
        for c, e in enumerate(self.refEdges):
            s = Geom.getCurvilinearAbscissa(e)
            e = Converter.rmVars(e, ['u'])
            e = Converter.addVars([e, s])
            b = OCC.occ.meshOneEdge(self.hook, c+1, -1, -1, -1, -1, e)
            nedges.append(b)

        zones = Internal.getZones(self.RefMeshUV)
        for i, z in enumerate(zones): # for each face
            self.dx1[i+1][:] = 0.
            self.dy1[i+1][:] = 0.
            self.dz1[i+1][:] = 0.

            wires = OCC.occ.meshEdgesOfFace(self.hook, i+1, nedges)
            for c, loops in enumerate(wires):
                for d, w in enumerate(loops):
                    # switch edge to u,v
                    b = w[1]
                    b[0,:] = b[3,:]
                    b[1,:] = b[4,:]
                    b[2,:] = 0.
                    bo = self.wires[i+1][c][d][1] # already in uv
                    inds = self.inds[i+1][c][d]
                    inds2 = self.inds2[i+1][c][d]

                    self.dx1[i+1][inds[:]-1] = b[0,:] - bo[0,:]
                    self.dy1[i+1][inds[:]-1] = b[1,:] - bo[1,:]
                    self.dz1[i+1][inds[:]-1] = b[2,:] - bo[2,:]
                    self.dx1[i+1][inds2[:]-1] = b[0,:] - bo[0,:]
                    self.dy1[i+1][inds2[:]-1] = b[1,:] - bo[1,:]
                    self.dz1[i+1][inds2[:]-1] = b[2,:] - bo[2,:]

            # set displacement on surfaces (zoneName#bcName)
            self.DefTree[i+1].setBndSurfTo("%s#wall"%z[0], "imposed", [self.dx1[i+1],self.dy1[i+1],self.dz1[i+1]]) # [dx,dy,dz]

        # deform
        for i, z in enumerate(self.RefMeshUV2):
            self.DefTree[i+1].makeSources()
            self.DefTree[i+1].computeMeshDisplacement()

        # copy Displacement#0/DisplacementX to UV
        #zones1 = Internal.getZones(self.RefMeshUV)
        zones2 = Internal.getZones(self.RefMeshUV2)
        zones3 = Internal.getZones(self.RefMesh)
        for i, z1 in enumerate(zones3):
            cont = Internal.getNodeFromName1(z1, "GridCoordinates#Init")
            XA1 = Internal.getNodeFromName1(cont, "CoordinateX")[1]
            XA2 = Internal.getNodeFromName1(cont, "CoordinateY")[1]
            XA3 = Internal.getNodeFromName1(cont, "CoordinateZ")[1]
            cont = Internal.getNodeFromName1(z1, "GridCoordinates")
            XB1 = Internal.getNodeFromName1(cont, "CoordinateX")[1]
            XB2 = Internal.getNodeFromName1(cont, "CoordinateY")[1]
            XB3 = Internal.getNodeFromName1(cont, "CoordinateZ")[1]

            z2 = zones2[i]
            defcont = Internal.getNodeFromName1(z2, "Displacement#0")
            DA1 = Internal.getNodeFromName1(defcont, "DisplacementX")[1]
            DA2 = Internal.getNodeFromName1(defcont, "DisplacementY")[1]
            DA3 = Internal.getNodeFromName1(defcont, "DisplacementZ")[1]

            XB1[:] = XA1[:] + DA1[:len(DA1)//2]
            XB2[:] = XA2[:] + DA2[:len(DA2)//2]
            XB3[:] = XA3[:] + DA3[:len(DA3)//2]

            a = C.getFields(Internal.__GridCoordinates__, z1, api=3)[0]
            o = OCC.occ.evalFace(self.hook, a, i+1)
            zones3[i] = C.setFields([o], zones3[i], 'nodes')
            #C.convertPyTree2File(self.RefMeshUV2, 'out2.cgns')

        return self.RefMesh

def Loft(name="loft", listSketches=[], listGuides=[], close=True, degree=3, sewingTol=1.e-3,
         h=None, part=None):
    """Create a loft surface from sketches."""
    return Surface(name=name, listSketches=listSketches, listSketches2=listGuides,
                   type="loft", data={'close':close, 'degree':degree, 'sewingTol':sewingTol},
                   h=h, part=part)

def LoftSet(name="loftset", listSketches=[], listGuides=[], close=True, sewingTol=1.e-6, h=None, part=None):
    """Create a set of loft surfaces from sketches."""
    return Surface(name=name, listSketches=listSketches, listSketches2=listGuides,
                   type="loftSet", data={'close':close,'sewingTol':sewingTol}, h=h, part=part)

def Extrude(name="extrude", sketch=None, vector=(0,0,0), close=True, sewingTol=1.e-6,
            h=None, part=None):
    """Create a extruded surface from a sketch."""
    sketch1 = sketch.Copy()
    sketch1.shift(vector)
    return Surface(name=name, listSketches=[sketch,sketch1], listSketches2=[],
                   type="loftSet", data={'close':close,'sewingTol':sewingTol}, h=h, part=part)

def Revolve(name='revolve', sketch=None, center=(0,0,0), axis=(0,0,1), angle=360., h=None, part=None):
    """Create a revolution surface from a sketch."""
    return Surface(name=name, listSketches=[sketch],
                   data={'center':center, 'axis':axis, 'angle':angle},
                   type="revolve", h=h, part=part)

def Merge(name="compound", listSurfaces=[], sewingTol=-1., h=None, part=None):
    """Create a compound surface from a list of surfaces."""
    return Surface(name=name, listSurfaces=listSurfaces,
                   data={'sewingTol':sewingTol},
                   type="merge", h=h, part=part)

def MergeEdges(name="mergeEdges", listSketches=[], h=None, part=None):
    """Merge edges. Not a surface."""
    return Surface(name=name, listSketches=listSketches, type="mergeEdges", h=h, part=part)

def Fill(name="fill", sketch=None, continuity=0, reverse=0, h=None, part=None):
    """Create a surface that fill a sketch."""
    return Surface(name=name, listSketches=[sketch],
                   data={'continuity':continuity, 'reverse':reverse},
                   type="fill", h=h, part=part)

def Union(name="union", listSurfaces1=[], listSurfaces2=[], h=None, part=None):
    """Boolean union."""
    return Surface(name=name, listSurfaces=listSurfaces1,
                   listSurfaces2=listSurfaces2,
                   type="union", h=h, part=part)

def Sub(name="sub", listSurfaces1=[], listSurfaces2=[], h=None, part=None):
    """Boolean difference."""
    return Surface(name=name, listSurfaces=listSurfaces1,
                   listSurfaces2=listSurfaces2,
                   type="sub", h=h, part=part)

def Inter(name="inter", listSurfaces1=[], listSurfaces2=[], h=None, part=None):
    """Boolean intersection."""
    return Surface(name=name, listSurfaces=listSurfaces1,
                   listSurfaces2=listSurfaces2,
                   type="inter", h=h, part=part)

def FillLinear(name="linearFill", listPoints=[], continuity=0, h=None, part=None):
    """Fill a surface by lines between points."""
    lines = []
    ls = len(listPoints)
    for c in range(ls):
        if c < ls-1:
            l = Line(None, listPoints[c], listPoints[c+1], part=part)
        else:
            l = Line(None, listPoints[ls-1], listPoints[0], part=part)
        lines.append(l)
    sketch1 = Sketch(None, lines, part=part)
    surface1 = Fill(name, sketch1, continuity, h, part=part)
    return surface1

def Sphere(name="sphere", C=(0.,0.,0.), R=1., h=None, part=None):
    """Create a sphere of center C and radius R."""
    surface1 = Surface(name=name, data={'center': C, 'radius': R}, type="sphere", h=h, part=part)
    return surface1

def AddFillet(name="fillet", radius=1., h=None, part=None):
    """Add a fillet to all edges of surface."""
    surface1 = Surface(name=name, data={'radius':radius}, type='addFillet', h=h, part=part)
    return surface1

def Sweep(name="sweep", sketch=None, path=None, close=True, h=None, part=None):
    """Create a swept surface from sketch and path."""
    surface1 = Surface(name=name, type='sweep', listSketches=[sketch],
                       listSketches2=[path], data={'close':close}, h=h, part=part)
    return surface1

def FromCAD(name="extern", hook=None, h=None, part=None):
    """Create a surface from an external hook."""
    surface1 = Surface(name=name, type="fromcad", data={'hook':hook}, h=h, part=part)
    return surface1

#============================================================
class Volume2D():
    """Define a parametric 2D volume."""

    # Create a parametric 2D volume
    # IN: name: volume name (optional, auto-generated if None)
    # IN: listSketches: list of Sketch objects defining the bounded volume
    # IN: orders: optional ordering of sketches (-1 for reversed order)
    def __init__(self, name=None, listSketches=[], orders=[]):
        # name
        if name is not None: self.name = name
        else: self.name = getName("vol")
        # sketches that define the bounded volume
        self.sketches = listSketches
        # optional ordering of sketches
        self.orders = orders
        # reference mesh for Dmesh
        self.RefMesh = None # mesh (pytree)
        self.RefMesh2 = None # mesh with kplane (pytree)
        self.refBorders = None # borders of ref mesh (arrays)
        self.inds = None # indices of borders in refMesh BC
        self.inds2 = None # indices of borders in refMesh BC with kplane
        self.DefTree = None # def tree (pytree)

    # Call the 2D volume mesher
    # OUT: meshed 2D volume array
    def mesh(self):
        """Call the volume mesher."""
        import Generator, Transform
        # call sketch mesher
        borders = []
        for c, s in enumerate(self.sketches):
            m = s.mesh()
            if c < len(self.orders) and self.orders[c] == -1: m = Transform.reorder(m, (-1,2,3))
            borders += m
        borders = Converter.convertArray2Tetra(borders)
        borders = Transform.join(borders)
        m = Generator.T3mesher2D(borders, triangulateOnly=0, grading=1.1, metricInterpType=0)
        m = Transform.reorder(m, (1,))
        return m

    # Mesh 2D volume, return zone node
    # OUT: meshed volume as zone node
    def Mesh(self):
        """Mesh suface."""
        m = self.mesh()
        z = Internal.createZoneNode(self.name, m, [],
                                    Internal.__GridCoordinates__,
                                    Internal.__FlowSolutionNodes__,
                                    Internal.__FlowSolutionCenters__)
        return z

    # Mesh and store the mesh for future Dmesh
    # OUT: reference mesh zone node with additional UV coordinates and deformation tree
    def MeshAsReference(self):
        """Mesh and store the mesh for future Dmesh."""
        # keep borders
        self.refBorders = []
        for s in self.sketches: self.refBorders.append(s.mesh())

        # build refMesh
        self.RefMesh = self.Mesh()
        import Transform.PyTree as T
        import Transform
        import Post.PyTree as P
        a = C.convertArray2NGon(self.RefMesh, recoverBC=False)
        p = P.exteriorFaces(a)
        C._addBC2Zone(a, 'wall', 'BCWall', subzone=p)
        a = T.addkplane(a)
        a = T.contract(a, (0,0,0), (1,0,0), (0,1,0), 0.1)
        self.RefMesh2 = a
        R._copyGrid2GridInit(self.RefMesh, mode=1)

        # identify borders in bc
        bc = C.extractBCOfName(self.RefMesh2, "wall", reorder=False)[0]
        xc = Internal.getNodeFromName2(bc, "CoordinateX")
        self.dx1 = numpy.empty((xc[1].size), dtype=numpy.float64)
        self.dy1 = numpy.empty((xc[1].size), dtype=numpy.float64)
        self.dz1 = numpy.empty((xc[1].size), dtype=numpy.float64)
        a = C.getAllFields(bc, 'nodes', api=3)[0]
        hook = Converter.createHook(a, function='nodes')
        self.inds = []
        for borders in self.refBorders:
            out = []
            for b in borders:
                nodes = Converter.identifyNodes(hook, b)
                out.append(nodes)
            self.inds.append(out)
        self.inds2 = []
        for borders in self.refBorders:
            out = []
            for b in borders:
                b = Transform.translate(b, (0,0,0.1))
                nodes = Converter.identifyNodes(hook, b)
                out.append(nodes)
            self.inds2.append(out)
        Converter.freeHook(hook)

        # build defTree
        import Ael.Quantum as KDG
        DeformationArgs={
            "Approach"          :  "Quaternions",
            "Epsilon"           :  0.15,
            "Leafsize"          :  8,
            "OmpAllInOne"       :  True,
            "Ndivision"         :  100,
            "NullDisplacements" :  "Weighted",
            "Smoothing"         :  False,
            "printLevel"        :  0 }
        self.DefTree = KDG.KeDefGrid(self.RefMesh2, **DeformationArgs)
        self.DefTree.set_Amplitude(1.)
        return self.RefMesh

    # Mesh by deformation using stored reference mesh
    # OUT: deformed mesh zone node
    def Dmesh(self):
        """Mesh by deformation."""
        self.dx1[:] = 0.; self.dy1[:] = 0.; self.dz1[:] = 0.

        # call sketch mesher on borders
        for c, s in enumerate(self.sketches):
            out = s.rmesh(self.refBorders[c])
            for d, b in enumerate(out):
                b = out[d][1]
                bo = self.refBorders[c][d][1]
                inds = self.inds[c][d]
                inds2 = self.inds2[c][d]
                self.dx1[inds[:]-1] = b[0,:] - bo[0,:]
                self.dy1[inds[:]-1] = b[1,:] - bo[1,:]
                self.dz1[inds[:]-1] = b[2,:] - bo[2,:]
                self.dx1[inds2[:]-1] = b[0,:] - bo[0,:]
                self.dy1[inds2[:]-1] = b[1,:] - bo[1,:]
                self.dz1[inds2[:]-1] = b[2,:] - bo[2,:]
        # set displacement on surfaces (zoneName#bcName)
        self.DefTree.setBndSurfTo("%s#wall"%self.name, "imposed", [self.dx1,self.dy1,self.dz1]) # [dx,dy,dz]
        # deform
        self.DefTree.makeSources()
        self.DefTree.computeMeshDisplacement()

        # copy Displacement#0/DisplacementX to Coordinates
        zones = Internal.getZones(self.RefMesh)
        z1 = zones[0]
        cont = Internal.getNodeFromName1(z1, "GridCoordinates#Init")
        XA1 = Internal.getNodeFromName1(cont, "CoordinateX")[1]
        XA2 = Internal.getNodeFromName1(cont, "CoordinateY")[1]
        XA3 = Internal.getNodeFromName1(cont, "CoordinateZ")[1]
        cont = Internal.getNodeFromName1(z1, "GridCoordinates")
        XB1 = Internal.getNodeFromName1(cont, "CoordinateX")[1]
        XB2 = Internal.getNodeFromName1(cont, "CoordinateY")[1]
        XB3 = Internal.getNodeFromName1(cont, "CoordinateZ")[1]

        zones = Internal.getZones(self.RefMesh2)
        z2 = zones[0]
        defcont = Internal.getNodeFromName1(z2, "Displacement#0")
        DA1 = Internal.getNodeFromName1(defcont, "DisplacementX")[1]
        DA2 = Internal.getNodeFromName1(defcont, "DisplacementY")[1]
        DA3 = Internal.getNodeFromName1(defcont, "DisplacementZ")[1]

        XB1[:] = XA1[:] + DA1[:len(DA1)//2]
        XB2[:] = XA2[:] + DA2[:len(DA2)//2]
        XB3[:] = XA3[:] + DA3[:len(DA3)//2]

        return self.RefMesh

#============================================================
class Volume3D():
    """Define a parametric 3D volume."""

    # Create a parametric 3D volume
    # IN: name: volume name (optional, auto-generated if None)
    # IN: listSurfaces: list of Surface objects defining the bounded volume
    # IN: orders: optional ordering of surfaces (-1 for reversed order)
    def __init__(self, name=None, listSurfaces=[], orders=[]):
        # name
        if name is not None: self.name = name
        else: self.name = getName("vol")
        # surfaces that define the bounded volume
        self.surfaces = listSurfaces
        # optional ordering of surfaces
        self.orders = orders

    # Call the 3D volume mesher
    # OUT: meshed 3D volume array
    def mesh(self):
        """Call the volume mesher."""
        import Generator, Transform
        # call surface mesher
        borders = []
        for c, s in enumerate(self.surfaces):
            m = s.mesh()
            if c < len(self.orders) and self.orders[c] == -1: m = Transform.reorder(m, (-1,))
            borders += m
        borders = Transform.join(borders)
        # call volume mesher
        m = Generator.TetraMesher(borders)
        return m

    # Mesh 3D volume, return zone node
    # OUT: meshed volume as zone node
    def Mesh(self):
        """Call the volume mesher."""
        m = self.mesh()
        z = Internal.createZoneNode(self.name, m, [],
                                    Internal.__GridCoordinates__,
                                    Internal.__FlowSolutionNodes__,
                                    Internal.__FlowSolutionCenters__)
        return z

#============================================================
class Eq:
    """Define an equation."""

    # Create an equation
    # IN: expr1: left side of the equation (sympy expression or Scalar)
    # IN: expr2: right side of the equation (optional, defaults to None)
    # in expressions, you can use standard math functions (e.g. D.sympy.cos, D.sympy.exp, ...)
    def __init__(self, expr1, expr2=None, part=None):
        # references to the sympy equation
        self.s = sympy.Eq(expr1, expr2)
        if part is not None: part.registerEquation(self)

    # Analyse equation to return vars and symbols
    # OUT: tuple (vars: list of variable names, out: formatted expression string)
    def analyse(self):
        """Analyse equation to return vars and symbols."""
        keywords = ["=", "length", "*", "+", "-", "/", "cos", "sin", "(", ")"]
        pattern = f"({'|'.join(keywords)})"
        segments = re.split(pattern, self.expr)
        segments = [s.strip() for s in segments if s]  # cleanup
        # replace by their id
        out = ''; vars = []
        for s in segments:
            if s in DRIVER.scalars:
                id = DRIVER.scalars[s].name
                out += id
                vars.append(id)
            else: out += s
        return vars, out

#============================================================
class Lt:
    """Define constraint inequation (less than)."""

    # Create a less-than constraint inequation
    # IN: expr1: left side of the inequality (sympy expression or Scalar)
    # IN: expr2: right side of the inequality (optional, defaults to None)
    def __init__(self, expr1, expr2=None, part=None):
        # references to the sympy inequality
        self.s = sympy.Lt(expr1, expr2)
        if part is not None: part.registerInequation(self)

#============================================================
class Le:
    """Define a constraint inequation (less than or equal)."""

    # Create a less-than-or-equal constraint inequation
    # IN: expr1: left side of the inequality (sympy expression or Scalar)
    # IN: expr2: right side of the inequality (optional, defaults to None)
    def __init__(self, expr1, expr2=None, part=None):
        # references to the sympy inequality
        self.s = sympy.Le(expr1, expr2)
        if part is not None: part.registerInequation(self)

#============================================================
class Gt:
    """Define a constraint inequation (greater than)."""

    # Create a greater-than constraint inequation
    # IN: expr1: left side of the inequality (sympy expression or Scalar)
    # IN: expr2: right side of the inequality (optional, defaults to None)
    def __init__(self, expr1, expr2=None, part=None):
        # references to the sympy inequality
        self.s = sympy.Gt(expr1, expr2)
        if part is not None: part.registerInequation(self)

#============================================================
class Ge:
    """Define a constraint inequation (greater than or equal)."""

    # Create a greater-than-or-equal constraint inequation
    # IN: expr1: left side of the inequality (sympy expression or Scalar)
    # IN: expr2: right side of the inequality (optional, defaults to None)
    def __init__(self, expr1, expr2=None, part=None):
        # references to the sympy inequality
        self.s = sympy.Ge(expr1, expr2)
        if part is not None: part.registerInequation(self)

#============================================================
class Ne:
    """Define a constraint inequation (not equal)."""

    # Create a not-equal constraint inequation
    # IN: expr1: left side of the inequality (sympy expression or Scalar)
    # IN: expr2: right side of the inequality (optional, defaults to None)
    def __init__(self, expr1, expr2=None, part=None):
        # references to the sympy inequality
        self.s = sympy.Ne(expr1, expr2)
        if part is not None: part.registerInequation(self)

#============================================================
class Part:
    """Part is parametric model."""
    def __init__(self, name=None):
        # part name
        if name is not None: self.name = name
        else: self.name = getName("part")
        # all parameters of this part
        self.scalars = {} # id -> scalar
        self.vec2 = {} # vec2
        self.points = {} # points
        self.grids = {} # grids
        # db
        self.db = None # optional db
        # all entities
        self.edges = {} # edges
        self.sketches = {} # wires
        self.surfaces = {} # shapes
        # all equations
        self.equationCount = 0
        self.equations = {} # equations
        # all inequations
        self.inequationCount = 0
        self.inequations = {} # inequations
        # global position of part and assembly type
        self.position = None
        self.rotation = None
        self.assembly = None
        # updated by solve
        self.solution = None # solution of system in sympy symbols
        self.params = None # all model params in sympy symbols
        self.freeParams = None # all model free params in sympy symbols (set order)
        # DOE
        self.doeFileName = 'doe.hdf'
        self.doeRange = [] # list free param->discretized range
        self.doeSize = [] # list free param->size of discretization
        self.iter = None # itertools iterator on DOE
        # ROM
        self.romFileName = 'rom.hdf'
        self.K = 0 # reduced dimension
        self.mean = None
        self.Phi = None # POD vectors
        self.ak = None # POD coefficients of each mesh in doe
        # register part in Driver
        DRIVER.registerPart(self)

    def Scalar(self, name=None, value=0.):
        """Create a parametric scalar."""
        s = Scalar(name, value, self)
        return s

    def Vec2(self, name=None, value=(0.0,0.0)):
        """Create a vector of two coordinates."""
        s = Vec2(name, value)
        return s

    def Point(self, name=None, value=(0.0,0.0,0.0)):
        """Create a point."""
        s = Point(name, value, self)
        return s

    def Grid(self, name=None, Xo=(0.0,0.0,0.0), Xf=(0.0,0.0,0.0), N=(2,2,2)):
        """Create a grid."""
        s = Grid(name, Xo, Xf, N, self)
        return s

    def Entity(self, name=None, listP=[], type=None, mesh=None):
        """Create an entity."""
        s = Entity(name, listP, type, mesh, self)
        return s

    def Line(self, name=None, P1=(0.,0.,0.), P2=(0.,0.,0.)):
        """Define a parametric line."""
        s = Entity(name, data={"P1": P1, "P2": P2}, type="line", part=self)
        return s

    def Polyline(self, name=None, Points=[]):
        """Define a parametric polyline."""
        s = Entity(name, data={"Points": Points}, type="polyline", part=self)
        return s

    def Spline1(self, name=None, CPs=[]):
        """Define a parametric spline from control points."""
        s = Entity(name, data={"Points": CPs}, type="spline1", part=self)
        return s

    def Spline2(self, name=None, Ps=[]):
        """Define parametric spline from approcmiated points."""
        s = Entity(name, data={"Points": Ps}, type="spline2", part=self)
        return s

    def Spline3(self, name=None, PGrid=None, mesh=None):
        """Define parametric spline from grid."""
        s = Entity(name, data={"Grid": PGrid}, mesh=mesh, type="spline3", part=self)
        return s

    def Circle(self, name=None, C=(0.,0.,0.), R=1.):
        """Define parametric circle."""
        s = Entity(name, data={"Center": C, "R": R}, type="circle", part=self)
        return s

    def Ellipse(self, name=None, C=(0.,0.,0.), R1=1., R2=1.):
        """Define parametric ellipse."""
        s = Entity(name, data={"Center": C, "R1": R1, "R2": R2}, type="ellipse", part=self)
        return s

    def SuperEllipse(self, name=None, C=(0.,0.,0.), R1=1., R2=1., N=4, samples=36):
        """Define parametric super ellipse."""
        s = Entity(name, data={"Center": C, "R1": R1, "R2": R2, "N": N, "Samples": samples}, type="superellipse", part=self)
        return s

    def Arc(self, name=None, P1=(0.,0.,0.), P2=(0.,0.,0.), P3=(0.,0.,0.)):
        """"Define parametric arc."""
        s = Entity(name, data={"P1": P1, "P2": P2, "P3": P3}, type="arc", part=self)
        return s

    def Naca(self, name=None, M=0., P=0., e=12.):
        """Define parametric NACA profile."""
        s = Entity(name, data={"M": M, "P": P, "e": e}, type="naca4", part=self)
        return s

    def Airfoil(self, name=None, type="ONERA/ONERAOA213AIRFOIL"):
        """Define non parametric airfoil."""
        s = Entity(name, data={"type": type}, type="airfoil", part=self)
        return s

    def Sketch(self, name=None, listEntities=[], data={}, h=None, bctype=None, bcdata=None):
        """Create a sketch for list of entities."""
        s = Sketch(name, listEntities, data, h, bctype, bcdata, part=self)
        return s

    def Surface(self, name=None, listSketches=[], listSketches2=[], listSurfaces=[], listSurfaces2=[], data={},
                h=None, type="loft", bctype=None, bcdata=None):
        """Create a surface."""
        s = Surface(name, listSketches, listSketches2, listSurfaces, listSurfaces2, data, h,
                    type, bctype, bcdata, part=self)
        return s

    def Loft(self, name="loft", listSketches=[], listGuides=[], close=True,
             degree=3, sewingTol=1.e-3, h=None):
        """Create a loft surface from sketches."""
        s = Surface(name=name, listSketches=listSketches, listSketches2=listGuides,
                    type="loft", data={'close':close,'degree':degree,'sewingTol':sewingTol}, h=h, part=self)
        return s

    def LoftSet(self, name="loftset", listSketches=[], listGuides=[], close=True,
                sewingTol=1.e-6, h=None):
        """Create a set of loft surfaces from sketches."""
        s = Surface(name=name, listSketches=listSketches, listSketches2=listGuides,
                    type="loftSet", data={'close':close,'sewingTol':sewingTol}, h=h, part=self)
        return s

    def Extrude(self, name="extrude", sketch=None, vector=(0,0,0), close=True, h=None, part=None):
        """Create a extruded surface from a sketch."""
        sketch1 = sketch.Copy()
        sketch1.shift(vector)
        s = Surface(name=name, listSketches=[sketch,sketch1], listSketches2=[],
                    type="loftSet", data={'close':close,'sewingTol':1.e-6}, h=h, part=self)
        return s

    def Revolve(self, name='revolve', sketch=None, center=(0,0,0), axis=(0,0,1), angle=360., h=None):
        """Create a revolution surface from a sketch."""
        s = Surface(name=name, listSketches=[sketch],
                    data={'center':center, 'axis':axis, 'angle':angle},
                    type="revolve", h=h, part=self)
        return s

    def Merge(self, name="compound", listSurfaces=[], sewingTol=-1., h=None):
        """Create a compound surface from a list of surfaces."""
        s = Surface(name=name, listSurfaces=listSurfaces,
                    data={'sewingTol':sewingTol},
                    type="merge", h=h, part=self)
        return s

    def MergeEdges(self, name="mergeEdges", listSketches=[], h=None):
        """Merge edges. Not a surface."""
        s = Surface(name=name, listSketches=listSketches, type="mergeEdges", h=h, part=self)
        return s

    def Fill(self, name="fill", sketch=None, continuity=0, reverse=0, h=None):
        """Create a surface that fill a sketch."""
        s = Surface(name=name, listSketches=[sketch],
                    data={'continuity':continuity, 'reverse':reverse},
                    type="fill", h=h, part=self)
        return s

    def Union(self, name="union", listSurfaces1=[], listSurfaces2=[], h=None):
        """Boolean union."""
        s = Surface(name=name, listSurfaces=listSurfaces1,
                    listSurfaces2=listSurfaces2,
                    type="union", h=h, part=self)
        return s

    def Sub(self, name="sub", listSurfaces1=[], listSurfaces2=[], h=None):
        """Boolean difference."""
        s = Surface(name=name, listSurfaces=listSurfaces1,
                    listSurfaces2=listSurfaces2,
                    type="sub", h=h, part=self)
        return s

    def Inter(self, name="inter", listSurfaces1=[], listSurfaces2=[], h=None):
        """Boolean intersection."""
        s = Surface(name=name, listSurfaces=listSurfaces1,
                    listSurfaces2=listSurfaces2,
                    type="inter", h=h, part=self)
        return s

    def FillLinear(self, name="linearFill", listPoints=[], continuity=0, h=None):
        """Fill a surface by lines between points."""
        s = FillLinear(name, listPoints, continuity, h, part=self)
        return s

    def Sphere(self, name="sphere", C=(0.,0.,0.), R=1., h=None):
        """Create a sphere of center C and radius R."""
        s = Surface(name=name, data={'center': C, 'radius': R}, type="sphere", h=h, part=self)
        return s

    def Sweep(self, name="sweep", sketch=None, path=None, close=True, h=None):
        """Create a swept surface from sketch and path."""
        s = Surface(name=name, type='sweep', listSketches=[sketch],
                    listSketches2=[path], data={'close':close}, h=h, part=self)
        return s

    def FromCAD(self, name="fromcad", hook=None, h=None):
        """Create a surface from an external hook."""
        s = Surface(name=name, type="fromcad", data={'hook':hook}, h=h, part=self)
        return s

    def Eq(self, expr1, expr2=None):
        s = Eq(expr1, expr2, self)
        return s

    def Lt(self, expr1, expr2=None):
        s = Lt(expr1, expr2, self)
        return s

    def Le(self, expr1, expr2=None):
        s = Lt(expr1, expr2, self)
        return s

    def Gt(self, expr1, expr2=None):
        s = Gt(expr1, expr2, self)
        return s

    def Ge(self, expr1, expr2=None):
        s = Ge(expr1, expr2, self)
        return s

    def Ne(self, expr1, expr2=None):
        s = Ne(expr1, expr2, self)
        return s

    # Register parametric scalar
    # IN: s: Scalar object to register
    def registerScalar(self, s):
        """Register parametric scalar."""
        self.scalars[s.name] = s # name -> scalar

    # Register parametric vec2
    # IN: s: vec2 object to register
    def registerVec2(self, s):
        """Register parametric vec2."""
        self.vec2[s.name] = s # name -> vec2

    # Register parametric point
    # IN: p: Point object to register
    def registerPoint(self, p):
        """Register parametric point."""
        self.points[p.name] = p

    # Register parametric grid
    # IN: p: Grid object to register
    def registerGrid(self, p):
        """Register parametric grid."""
        self.grids[p.name] = p

    # Register parametric entity
    # IN: e: Entity object to register
    def registerEdge(self, e):
        """Register parametric entity."""
        self.edges[e.name] = e

    # Register parametric sketch
    # IN: e: Sketch object to register
    def registerSketch(self, e):
        """Register parametric sketch."""
        self.sketches[e.name] = e

    # Register parametric surface
    # IN: e: Surface object to register
    def registerSurface(self, e):
        """Register parametric surface."""
        self.surfaces[e.name] = e

    # Register equation
    # IN: eq: Eq object to register
    def registerEquation(self, eq):
        """Register equation."""
        self.equations["EQUATION%04d"%self.equationCount] = eq
        self.equationCount += 1
        # all concerned Scalar are tagged as free parameters
        symbols = eq.s.free_symbols
        for s in symbols:
            scalar = self.scalars[s.name]
            if scalar.range is None:
                scalar.range = [-999.99, 999.99] # adjustable range

    # Register inequation
    # IN: eq: Lt/Le/Gt/Ge/Ne object to register
    def registerInequation(self, eq):
        """Register inequation."""
        self.inequations["INEQUATION%04d"%self.equationCount] = eq
        self.inequationCount += 1
        # all concerned Scalar are tagged as free parameters
        symbols = eq.s.free_symbols
        for s in symbols:
            scalar = self.scalars[s.name]
            if scalar.range is None:
                scalar.range = [-999.99, 999.99] # adjustable range

    # Print registered entities
    def print(self, shift=0):
        """Print registered entities."""
        for k in self.scalars:
            print(" "*shift, "Scalar:", k)
            self.scalars[k].print(shift+4)
        for k in self.points:
            print(" "*shift, "Point:", k)
            self.points[k].print(shift+4)
        for k in self.edges:
            print(" "*shift, "Edge:", k)
            self.edges[k].print(shift+4)
        for k in self.sketches:
            print(" "*shift, "Sketch:", k)
            self.sketches[k].print(shift+4)
        for k in self.surfaces:
            print(" "*shift, "Surf:", k)
            self.surfaces[k].print(shift+4)
        for k in self.equations:
            print(" "*shift, "Eq:", k)
            #self.equations[k].print(shift+4)

    # Update all entities from parameters
    def update(self):
        """Update all entities from parameters."""
        for k in self.edges: self.edges[k].update()
        for k in self.sketches: self.sketches[k].update()
        for k in self.surfaces: self.surfaces[k].update()

    # Solve equations to get free parameters
    # OUT: tuple (solution: dict of solved values, freeParams: list of remaining free parameters)
    def solve(self):
        """Solve equations to get free parameters."""
        # get params
        params = []
        for s in self.scalars:
            mu = self.scalars[s]
            if mu.isFree(): params.append(mu)
        params.reverse() # reverse order to solve for explicit variables
        print('SOLVE: params =', params)

        # get equations, sub fixed params
        equations = []
        for e in self.equations:
            eq = self.equations[e]
            equations.append(eq.s)
            for s in self.scalars:
                mu = self.scalars[s]
                if not mu.isFree(): eq.s.subs(mu, mu.v)
        print('SOLVE: eqs =', equations)

        # solve([eq0,eq1], [x0,x1])
        solution = sympy.solve(equations, params, dict=True)
        print('SOLVE: sol =', solution)
        if len(solution) == 0:
            print('SOLVE: no solution.')
        elif len(solution) > 1:
            print('SOLVE: many solutions, taking first.')
            solution = solution[0]
        else:
            solution = solution[0]

        # number of free vars
        nparams = len(params)
        neqs = len(equations)
        nd = nparams - neqs
        print("SOLVE: nparams=", nparams)
        print("SOLVE: neqs=", neqs)
        print("SOLVE: free params=", nd)

        # who is free and valid at the end?
        freeParams = params[:]
        for s in solution:
            if solution[s].is_Float or solution[s].is_Integer or solution[s].is_Rational:
                print('SOLVE: fixed', s, 'to', solution[s])
                self.scalars[s.name].v = solution[s]
                if self.scalars[s.name].check(): print('=> valid')
                else: print('=> invalid')
            freeParams.remove(s)
        print('SOLVE: free vars=', freeParams)

        self.solution = solution
        self.params = params
        self.freeParams = freeParams

        return freeParams

    # Instantiate all parameters from given values of free parameters
    def instantiate(self, paramValues):
        if self.solution is None: # solve or solve2 has not been called before
            if self.freeParams is None:
                raise ValueError("instantiate: set freeParams manually or call solve or solve2.")
            return self.instantiate2(paramValues)
        else: # called after solve
            return self.instantiate1(paramValues)

    # Instantiate all parameters from given values of free parameters
    # solve or solve2 must have been called before
    # IN: paramValues: dict of free parameters with their values
    # OUT: True if all values are valid (in range and satisfy inequations), False otherwise
    def instantiate1(self, paramValues):
        """Instantiate all from given paramValues."""
        valid = True # return
        # set free params from input
        error = False; msg = ''
        for f in self.freeParams:
            if f.name not in paramValues:
                if msg != '': msg += 'ValueError: '
                msg += "instantiate: you must specify: %s.\n"%f.name
                error = True
            else:
                self.scalars[f.name].v = paramValues[f.name]
                print('SET: fixed', f, '=', paramValues[f.name])
                if self.scalars[f.name].check(): print('SET: => valid')
                else: print('SET: => invalid'); valid = False

        if error:
            raise ValueError(msg + "ValueError: instantiate: stopping.")

        # set other vars with equations
        soli = self.solution.copy()
        for s in soli:
            for f in self.freeParams:
                soli[s] = soli[s].subs(f, paramValues[f.name])

        # check validity for ranges
        for s in soli:
            if soli[s].is_Float or soli[s].is_Integer or soli[s].is_Rational:
                print('SET: fixed', s, '=', soli[s])
                self.scalars[s.name].v = soli[s]
                if self.scalars[s.name].check(): print('SET: => valid')
                else: print('SET: => invalid'); valid = False
            else: print('SET: some variables were not instantiated'); valid = False

        # Check validity for inequations
        params = {}
        for f in paramValues: params[self.scalars[f]] = paramValues[f]
        for s in soli:
            if soli[s].is_Float or soli[s].is_Integer or soli[s].is_Rational:
                params[s] = self.scalars[s.name].v

        for c, e in enumerate(self.inequations):
            ret = self.inequations[e].s.subs(params)
            #ret = self.inequations[e].s.evalf()
            if ret: print('SET: => ineq %d is valid'%c)
            else: print("SET: => ineq %d is invalid"%c); valid = False

        # update geometries
        self.update()

        # return True if valid in range and inequation constraints
        return valid

    # Solve equations to get free parameters, replace non linear functions by linear ones
    def solve2(self):
        """Solve equations to get free parameters."""
        # get params
        params = []
        for s in self.scalars:
            mu = self.scalars[s]
            if mu.isFree(): params.append(mu)
        params.reverse() # reverse order to solve for explicit variables
        print('SOLVE: params=', params)

        # get equations, sub fixed params, replace cos/sin/log to get linear equations
        equations = []
        for e in self.equations:
            eq = self.equations[e]
            eqs = eq.s
            eqs = eqs.replace(sympy.cos, lambda e: 1+e)
            eqs = eqs.replace(sympy.sin, lambda e: e)
            eqs = eqs.replace(sympy.tan, lambda e: e)
            eqs = eqs.replace(sympy.log, lambda e: e)
            eqs = eqs.replace(sympy.pi, 3.14)
            eqs = eqs.replace(lambda e: e.is_Pow, lambda e: e)
            eqs = eqs.replace(lambda e: isinstance(e, sympy.Mul) and any(t.is_Pow and t.exp < 0 for t in e.args),
                              lambda e: sympy.Mul(*[t.base**(-t.exp) if t.is_Pow and t.exp < 0 else t for t in e.args]))
            equations.append(eqs)
            for s in self.scalars:
                mu = self.scalars[s]
                if not mu.isFree(): eqs.subs(mu, mu.v)
        print('SOLVE: eqs=', equations)

        # solve([eq0,eq1], [x0,x1])
        solution = sympy.solve(equations, params, dict=True)
        if len(solution) == 0:
            print('SOLVE: no solution')
        elif len(solution) > 1:
            print('SOLVE: many solutions, taking first.')
            solution = solution[0]
        else:
            solution = solution[0]

        # number of free vars
        nparams = len(params)
        neqs = len(equations)
        nd = nparams - neqs
        print("SOLVE: nparams =", nparams)
        print("SOLVE: neqs =", neqs)
        print("SOLVE: free params =", nd)

        # who is free and valid at the end?
        freeParams = params[:]
        for s in solution:
            if solution[s].is_Float or solution[s].is_Integer or solution[s].is_Rational:
                print('SOLVE: fixed', s, 'to', solution[s])
                self.scalars[s.name].v = solution[s]
                if self.scalars[s.name].check(): print('=> valid')
                else: print('=> invalid')
            freeParams.remove(s)
        print('SOLVE: free vars=', freeParams)

        self.solution = None # solution is fake because of replace
        self.params = params
        self.freeParams = freeParams

        return freeParams

    # Instantiate2 all parameters from given free parameters value
    # Solve or solve2 dont have to be called, numerical solution
    def instantiate2(self, paramValues):
        """Instantiate all from given paramValues."""
        valid = True # return
        # get params
        params = []; guess = []
        for s in self.scalars:
            mu = self.scalars[s]
            if mu.isFree():
                params.append(mu)
                guess.append(mu.v)
        params.reverse() # reverse order to solve for explicit variables
        guess.reverse()

        # get equations, sub fixed params
        equations = []
        for e in self.equations:
            eq = self.equations[e]
            equations.append(eq.s)
            for s in self.scalars:
                mu = self.scalars[s]
                if not mu.isFree(): eq.s.subs(mu, mu.v)

        # ajout des equations de set sur les free vars
        for p in paramValues:
            equations.append(sympy.Eq(self.scalars[p], paramValues[p]))
        soli = sympy.nsolve(equations, params, guess)

        # check validity for ranges
        for c, val in enumerate(soli):
            s = params[c]
            print('SET: fixed', s.name, '=', val)
            self.scalars[s.name].v = val
            if self.scalars[s.name].check(): print('SET: => valid')
            else: print('SET: => invalid'); valid = False

        # Check validity for inequations
        params2 = {}
        for f in paramValues: params2[self.scalars[f]] = paramValues[f]
        for c, val in enumerate(soli):
            s = params[c]
            params2[s.name] = self.scalars[s.name].v

        for c, e in enumerate(self.inequations):
            ret = self.inequations[e].s.subs(params2)
            #ret = self.inequations[e].s.evalf()
            if ret: print('SET: => ineq %d is valid'%c)
            else: print("SET: => ineq %d is invalid"%c); valid = False

        # update geometries
        self.update()

        # return True if valid in range and inequation constraints
        return valid

    # Write CAD for part
    def writeCAD(self, fileName, format="fmt_step"):
        """Write part."""
        hook = OCC.createEmptyCAD(fileName, format)
        for f in self.sketches:
            fh = self.sketches[f]
            if fh.hook is not None: hook = OCC.mergeCAD([hook, fh.hook])
        for f in self.surfaces:
            fh = self.surfaces[f]
            if fh.hook is not None: hook = OCC.mergeCAD([hook, fh.hook])
        OCC.writeCAD(hook, fileName, format)
        OCC.freeHook(hook)

    # write point and part information in .runData.json
    def writePoint(self, point):
        import json
        data = {"parameters": point}
        bcDict = {}
        if not self.surfaces: # empty surfaces, 2D problem
            n = 0
            for ns in self.sketches:
                s = self.sketches[ns]
                if s.hook is None:
                    raise ValueError('writePoint: CAD is not instantiated.')
                nb = OCC.getNbEdges(s.hook)
                data[s.name] = [i+n for i in range(1, nb+1)]
                bcDict[s.name] = {"type": s.bctype} | s.bcdata
                n += nb
        else: # non empty surfaces, 3d problem
            n = 0
            for ns in self.surfaces:
                s = self.surfaces[ns]
                if s.hook is None:
                    raise ValueError('writePoint: CAD is not instantiated.')
                nb = OCC.getNbFaces(s.hook)
                data[s.name] = [i+n for i in range(1, nb+1)]
                bcDict[s.name] = {"type": s.bctype} | s.bcdata
                n += nb

        data["bcDict"] = bcDict
        with open(".runData.json", "w", encoding="utf-8") as f:
            json.dump(data, f, indent=4)

    # Finite difference of free parameters on discrete mesh
    # Compute derivatives dX/dmu on entity
    # IN: entity: Entity/Sketch/Surface object to compute derivatives on
    # IN: mesh: optional mesh array (for rmesh-based differentiation)
    # IN: Mesh: optional mesh zone node (for deformation-based differentiation)
    # IN: freeParams: optional free parameter(s) to differentiate (str, list, or None for all)
    # IN: deps: finite difference step size (default: 1.e-6)
    def _dXdmu(self, entity, mesh=None, Mesh=None, freeParams=None, deps=1.e-6):
        """Compute derivatives dX/dmu on entity."""
        import KCore

        if len(self.freeParams) == 0:
            print("Warning: no free vars.")
            return None

        if freeParams is None: # no param given
            listVars = self.freeParams
        elif isinstance(freeParams, str): # free param given by name
            listVars = []
            for f in self.freeParams:
                if self.scalars[f.name].name == freeParams: listVars.append(f)
        elif isinstance(freeParams, list): # suppose list of names
            listVars = []
            for f in self.freeParams:
                if self.scalars[f.name].name in freeParams: listVars.append(f)
        else:
            raise TypeError("Warning: dXdmu: incorrect freevars.")

        if mesh is not None: # array (by rmesh)
            #mesho = Converter.copy(mesh)
            for c, f in enumerate(listVars):
                # free vars value dict
                d = {}
                for q in self.freeParams:
                    d[q.name] = self.scalars[q.name].v
                d[f.name] += deps
                print("DIFF on: ", f.name)
                # update CAD at param+eps
                self.instantiate(d)
                mesho = entity.rmesh(mesh)
                # get derivatives
                Converter._addVars(mesh, ['dXd%d'%c, 'dYd%d'%c, 'dZd%d'%c])
                for p, m in enumerate(mesh):
                    pos1 = KCore.isNamePresent(m, 'dXd%d'%c)
                    pos2 = KCore.isNamePresent(m, 'dYd%d'%c)
                    pos3 = KCore.isNamePresent(m, 'dZd%d'%c)
                    p1x = m[1]
                    p2x = mesho[p][1]
                    p1x[pos1,:] = (p2x[0,:]-p1x[0,:])/deps
                    p1x[pos2,:] = (p2x[1,:]-p1x[1,:])/deps
                    p1x[pos3,:] = (p2x[2,:]-p1x[2,:])/deps
                #Converter.convertArrays2File(mesh, "out1.plt")
                #Converter.convertArrays2File(mesho, "out2.plt")

        else: # pyTree (by deformation)
            Mesho = Internal.copyTree(Mesh)
            zoneso = Internal.getZones(Mesho)
            for c, f in enumerate(listVars):
                # free vars value dict
                d = {}
                for q in self.freeParams:
                    d[q.name] = self.scalars[q.name].v
                d[f.name] += deps
                print("DIFF on: ", f.name)
                # update CAD at param+eps
                self.instantiate(d)
                # deform reference mesh to match parameters
                # if entity is sketch, new mesh
                # if entity is surface, ref surface deformed
                Meshd = entity.Dmesh()
                #C.convertPyTree2File(Meshd, 'out1.cgns')
                #C.convertPyTree2File(Mesho, 'out2.cgns')

                C._initVars(Mesh, 'dXd%d'%c, 0.)
                C._initVars(Mesh, 'dYd%d'%c, 0.)
                C._initVars(Mesh, 'dZd%d'%c, 0.)
                zones1 = Internal.getZones(Mesh)
                zones2 = Internal.getZones(Meshd)
                for i, z1 in enumerate(zones1): # Mesh
                    z2 = zoneso[i] # Mesho
                    z3 = zones2[i] # Meshd
                    cont1 = Internal.getNodeFromName1(z1, 'GridCoordinates')
                    cont2 = Internal.getNodeFromName1(z2, 'GridCoordinates')
                    cont3 = Internal.getNodeFromName1(z3, 'GridCoordinates')
                    p1x = Internal.getNodeFromName2(cont3, 'CoordinateX')[1]
                    p2x = Internal.getNodeFromName2(cont2, 'CoordinateX')[1]
                    dx = Internal.getNodeFromName2(z1, 'dXd%d'%c)[1]
                    dx[:] = (p1x[:]-p2x[:])/deps
                    p1y = Internal.getNodeFromName2(cont3, 'CoordinateY')[1]
                    p2y = Internal.getNodeFromName2(cont2, 'CoordinateY')[1]
                    dy = Internal.getNodeFromName2(z1, 'dYd%d'%c)[1]
                    dy[:] = (p1y[:]-p2y[:])/deps
                    p1z = Internal.getNodeFromName2(cont3, 'CoordinateZ')[1]
                    p2z = Internal.getNodeFromName2(cont2, 'CoordinateZ')[1]
                    dz = Internal.getNodeFromName2(z1, 'dZd%d'%c)[1]
                    dz[:] = (p1z[:]-p2z[:])/deps
                # restore initital coordinates in mesh
                for i, z1 in enumerate(zones1):
                    z2 = zoneso[i]
                    cont1 = Internal.getNodeFromName1(z1, 'GridCoordinates')
                    cont2 = Internal.getNodeFromName1(z2, 'GridCoordinates')
                    p1x = Internal.getNodeFromName2(cont1, 'CoordinateX')[1]
                    p2x = Internal.getNodeFromName2(cont2, 'CoordinateX')[1]
                    p1x[:] = p2x[:]
                    p1y = Internal.getNodeFromName2(cont1, 'CoordinateY')[1]
                    p2y = Internal.getNodeFromName2(cont2, 'CoordinateY')[1]
                    p1y[:] = p2y[:]
                    p1z = Internal.getNodeFromName2(cont1, 'CoordinateZ')[1]
                    p2z = Internal.getNodeFromName2(cont2, 'CoordinateZ')[1]
                    p1z[:] = p2z[:]

        # restore original hook
        d = {}
        for q in self.freeParams:
            d[q.name] = self.scalars[q.name].v
        self.instantiate(d)

        return None

    # Finite difference derivative of distance on mesh
    # IN: entity: Entity/Sketch/Surface object to compute derivatives on
    # IN: mesh: optional mesh array (for rmesh-based differentiation)
    # IN: Mesh: optional mesh zone node (for deformation-based differentiation)
    # IN: freeParams: optional free parameter(s) to differentiate (str, list, or None for all)
    # IN: deps: finite difference step size (default: 1.e-6)
    # OUT: list of distance derivative arrays (one per free parameter)
    def dDdmu(self, entity, mesh=None, Mesh=None, freeParams=None, deps=1.e-6):
        """Compute derivatives dD/dmu on entity."""

        if len(self.freeParams) == 0:
            print("Warning: dDdmu: no free vars.")
            return None

        if freeParams is None: # no param given
            listVars = self.freeParams
        elif isinstance(freeParams, str): # free param given by name
            listVars = []
            for f in self.freeParams:
                if self.scalars[f.name].name == freeParams: listVars.append(f)
        elif isinstance(freeParams, list): # suppose list of names
            listVars = []
            for f in self.freeParams:
                if self.scalars[f.name].name in freeParams: listVars.append(f)
        else:
            raise TypeError("Warning: dXdmu: incorrect freevars.")

        dDdmu = []
        if mesh is not None: # array (by rmesh)
            import Geom
            for c, f in enumerate(listVars):
                # free vars value dict
                d = {}
                for q in self.freeParams:
                    d[q.name] = self.scalars[q.name].v
                d[f.name] += deps
                print("DIFF on: ", f.name)
                # update CAD at param+eps
                self.instantiate(d)
                mesho = entity.rmesh(mesh)
                dist = Geom.distance(mesh, mesho)/deps
                dDdmu.append(dist)

        else: # pyTree (by remesh)
            import Geom.PyTree as Geom
            Mesho = Internal.copyTree(Mesh)
            #zoneso = Internal.getZones(Mesho)
            for f in listVars:
                # free vars value dict
                d = {}
                for q in self.freeParams:
                    d[q.name] = self.scalars[q.name].v
                d[f.name] += deps
                print("DIFF on: ", f.name)
                # update CAD at param+eps
                self.instantiate(d)
                # deform reference mesh to match parameters
                # if entity is sketch, new mesh
                # if entity is surface, ref surface deformed
                Meshd = entity.Dmesh()
                dist = Geom.distance(Mesh, Meshd)/deps
                dDdmu.append(dist)

        # restore original hook
        d = {}
        for q in self.freeParams:
            d[q.name] = self.scalars[q.name].v
        self.instantiate(d)
        return dDdmu

    # Connect driver to database
    # IN: db: database object to connect to
    def connect(self, db):
        """Connect driver to db."""
        self.db = db

    # Set DOE deltas for free parameters
    # It is better to set them in scalar.range
    # IN: deltas: dict of deltas for each desired free parameter (default: {})
    # OUT: None (modifies self.doeRange and self.doeSize)
    def setDOE(self, deltas={}):
        # set default
        self.doeRange = []; self.doeSize = []
        for f in self.freeParams: # give order
            p = self.scalars[f.name]
            if len(p.range) == 3: # disc given in range
                mean = 0.5*(p.range[1] - p.range[0])
                tol = 1.e-11 + 1.e-14*mean
                self.doeRange.append(numpy.arange(p.range[0], p.range[1]+tol, p.range[2]))
                self.doeSize.append(p.range[2])
            else: # set to 2 points
                self.doeRange.append(numpy.linspace(p.range[0], p.range[1], 2))
                self.doeSize.append(2)

        # set dictionary (optional)
        for k in deltas: # free param names
            for c, f in enumerate(self.freeParams):
                if self.scalars[f.name].name == k:
                    p = self.scalars[f.name]
                    mean = 0.5*(p.range[1] - p.range[0])
                    tol = 1.e-11 + 1.e-14*mean
                    self.doeRange[c] = numpy.arange(p.range[0], p.range[1]+tol, deltas[k])
                    self.doeSize[c] = deltas[k]
        return None

    # Walk DOE (iterator), instantiate
    # Return the next valid free parameters point
    # OUT: dict of free parameter values (valid point) or None if DOE is exhausted
    def walkDOE(self):
        if self.iter is None:
            # set range
            self.setDOE()
            # create iterator
            ranges = []; size = 0
            for k in self.doeRange:
                ranges.append(k)
                size += k.size
            self.iter = itertools.product(*ranges)
        # iterate
        p = None
        while p is None:
            try: p = next(self.iter)
            except:
                # reach end
                return None
            if p is not None:
                # compute parametric point
                pt = {}
                for c, s in enumerate(self.freeParams):
                    pt[self.scalars[s.name].name] = p[c]
                # instantiate
                st = "DOE: Checking point: { "
                for k in pt: st += k+' = %g '%pt[k]
                st += ' }'
                print(st, flush=True)
                valid = self.instantiate(pt)
                if valid:
                    if self.db is not None:
                        exist = self.db.exist(pt)
                        if not exist: return pt
                        else:
                            print("DOE: => Already in db. Skipped.")
                            p = None
                    else: return pt
                else: p = None

    # Walk DOE1, instantiate, parallel CFD but sequential on parameters
    # OUT: dict of free parameter values (valid point) or None if DOE is exhausted
    def walkDOE1(self):
        if Cmpi.rank == 0:
            pt = self.walkDOE()
        else:
            pt = self.walkDOE()
        return pt

    # Walk DOE2, instantiate, parallel tasks (not on proc 0)
    # OUT: dict of free parameter values (valid point) or None if DOE is exhausted
    def walkDOE2(self):
        if Cmpi.rank == 0:
            if Cmpi.size > 1:
                free = Cmpi.recv()
                pt = self.walkDOE()
                if pt is None:
                    for i in range(1,Cmpi.size):
                        Cmpi.isend(None, dest=i)
                    return None
                else:
                    Cmpi.isend(pt, dest=free)
                    return 1
            else:
                pt = self.walkDOE()
                return pt

        else:
            Cmpi.isend(Cmpi.rank, dest=0, tag=1) # i am free
            pt = Cmpi.recv(source=0) # wait for task
        return pt

    # Walk DOE, instantiate, mesh, append snapshots to file, parallel
    # IN: entity: Entity/Sketch/Surface object to mesh
    def walkDOE3(self, entity):
        self.setDOE()
        ranges = []; size = 0
        for k in self.doeRange:
            ranges.append(range(k.size))
            size += k.size
        raf = size - size%Cmpi.size # remaining sequence to do

        for indexes in itertools.product(*ranges):
            # create value dict
            values = {}
            hash = self.getHash(indexes)
            for c, f in enumerate(self.freeParams):
                val = self.doeRange[c][indexes[c]]
                f = self.freeParams[c]
                p = self.scalars[f.name]
                values[p.name] = val
            if Cmpi.rank == hash%Cmpi.size and hash < raf:
                # instantiate and mesh
                self.instantiate(values)
                mesh = entity.mesh()
                if Cmpi.rank == 0:
                    self.addSnapshot(hash, mesh)
                    if Cmpi.size > 1: Cmpi.send(1, dest=1)
                else:
                    go = Cmpi.recv(source=Cmpi.rank-1)
                    self.addSnapshot(hash, mesh)
                    if Cmpi.rank < Cmpi.size-1: Cmpi.send(Cmpi.rank+1, dest=Cmpi.rank+1)
                Cmpi.barrier()
            elif Cmpi.rank == 0 and hash >= raf:
                # instantiate and mesh
                self.instantiate(values)
                mesh = entity.mesh()
                self.addSnapshot(hash, mesh)

    # Convert list of indexes to single hash integer (flatten)
    # IN: indexes: list of indexes (i,j,k,...) one for each parameter
    # OUT: single hash integer (flattened index)
    def getHash(self, indexes):
        hash = 0
        for c, i in enumerate(indexes):
            if c == 0: hash = i
            else: hash += i*self.doeSize[c-1]
        return hash

    # Convert hash to list of indexes
    # IN: hash: single hash integer
    # OUT: tuple of indexes (i,j,k,...) for each parameter
    def getInd(self, hash):
        hashcode = hash
        np = len(self.doeSize)
        out = []
        for c in range(np):
            prod = 1
            for s in self.doeSize[:np-c]: prod *= s
            h = hashcode // prod
            out.append(h)
            hashcode = hashcode - h*prod
        return out

    # Remesh input mesh to match nv points using refine (obsolete)
    # IN: mesh: input mesh array
    # IN: nv: target number of vertices
    # OUT: remeshed mesh array
    def remesh(self, mesh, nv):
        import Generator
        nm = mesh[1].shape[1]
        if nm != nv:
            power = (nv-1)*1./(nm-1)
            m = Generator.refine(mesh, power, dir=1)
        else: m = mesh
        return m

    # Create DOE file (to be replaced by DB)
    # IN: fileName: output file name
    def createDOE(self, fileName):
        self.doeFileName = fileName
        if Cmpi.rank > 0: return None
        t = C.newPyTree(['Parameters', 'Snapshots'])
        for c, k in enumerate(self.doeRange):
            node = ["p%05d"%c, k, [], 'parameter_t']
            t[2][1][2].append(node)
        C.convertPyTree2File(t, self.doeFileName)
        return None

    # Add snapshot to file (to be replaced by DB)
    # IN: hashcode: hash code for the snapshot
    # IN: msh: mesh array to add as snapshot
    def addSnapshot(self, hashcode, msh):
        import Converter.Distributed as Distributed
        import Transform
        msh = Converter.extractVars(msh, ['x','y','z'])
        msh = Transform.join(msh) # merge mesh
        node = ["%05d"%hashcode, msh[1], [], 'snapshot_t']
        Distributed.writeNodesFromPaths(self.doeFileName, 'CGNSTree/Snapshots', node)
        print("ADD: snapshot %d added."%hashcode, flush=True)
        return None

    # Read a snapshot, return a mesh array (to be replaced by DB)
    # IN: hashcode: hash code of the snapshot to read
    # OUT: mesh array
    def readSnaphot(self, hashcode):
        import Converter.Distributed as Distributed
        nodes = Distributed.readNodesFromPaths(self.doeFileName, ['CGNSTree/Snapshots/%05d'%hashcode])
        msh = nodes[0][1]
        msh = ['x,y,z', msh, msh.shape[1], 1, 1]
        return msh

    # Read all snapshots, return a flatten matrix
    # IN: paramSlab: optional tuple of (start, end) ranges for each parameter
    # OUT: flattened matrix of all snapshot coordinates
    def readAllSnapshots(self, paramSlab=None):
        ranges = []; np = 0
        if paramSlab is None: # full range
            for k in self.doeRange:
                ranges.append(range(k.size))
                np += k.size
        else: # given range
            for k in paramSlab:
                ranges.append(range(k[0],k[1]))
                np += k[1]-k[0]
        m = self.readSnaphot(0)
        nv = m[1].shape[1]
        F = numpy.empty( (nv*3, np), dtype=numpy.float64)

        for indexes in itertools.product(*ranges):
            hash = self.getHash(indexes)
            m = self.readSnaphot(hash)
            m = self.remesh(m, nv)
            m = m[1].ravel('k')
            F[:,hash] = m[:]
        return F

    # Write ROM (Reduced Order Model) to file
    # IN: fileName: output file name
    def writeROM(self, fileName):
        self.romFileName = fileName
        if Cmpi.rank > 0: return None
        t = C.newPyTree(['POD'])
        node = ["phi", self.Phi, [], 'phi_t']
        t[2][1][2].append(node)
        C.convertPyTree2File(t, self.romFileName)
        return None

    # Build POD (Proper Orthogonal Decomposition) from full matrix F, keep K modes
    # IN: F: full matrix of snapshot coordinates (nv*3 x np)
    # IN: K: number of modes to keep (default: -1 for all)
    # OUT: tuple (Phi: POD vectors, S: singular values, Vt: transposed right singular vectors)
    def createROM(self, F, K=-1):
        # on deformation from
        mean = numpy.mean(F, axis=1, keepdims=True)
        self.mean = mean # average mesh
        #F = F - mean
        Phi, S, Vt = numpy.linalg.svd(F, full_matrices=False)
        # energy of each modes
        #energy = S**2 / numpy.sum(S**2)
        if K > 0: self.K = K
        else: self.K = Phi.shape[1]
        self.Phi = Phi[:, 0:self.K]
        return Phi, S, Vt

    # Get POD mode as mesh
    # IN: i: mode index
    # OUT: mesh array for the specified mode
    def getMode(self, i):
        m = self.Phi[:,i]
        np = m.size//3
        m = m.reshape( (3,np) )
        m = ['x,y,z', m, np, 1, 1]
        return m

    # Get coordinates of mesh on POD basis and add to file
    # IN: hashcode: hash code for the snapshot
    # IN: msh: mesh array to project onto POD basis
    # OUT: coordinates (coefficients) of mesh on POD basis
    def addCoefs(self, hashcode, msh):
        import Converter.Distributed as Distributed
        coords = numpy.empty( (self.K), dtype=numpy.float64 )
        m = msh[1].ravel('k')
        for i in range(self.K):
            c0 = numpy.dot(self.Phi[:,i], m)
            coords[i] = c0
        node = ["%05d"%hashcode, coords, [], 'coeffs_t']
        Distributed.writeNodesFromPaths(self.romFileName, 'CGNSTree/POD', node)
        print("ADD: coeffs %d added."%hashcode)
        return coords

    # Add all coefficients for all DOE snapshots
    def addAllCoefs(self):
        ranges = []; size = 0
        for k in self.doeRange:
            ranges.append(range(k.size))
            size += k.size
        raf = size - size%Cmpi.size # remaining sequence to do

        m = self.readSnaphot(0)
        nv = m[1].shape[1]

        for indexes in itertools.product(*ranges):
            hash = self.getHash(indexes)
            if Cmpi.rank == hash%Cmpi.size and hash < raf:
                m = self.readSnaphot(hash)
                m = self.remesh(m, nv)
                if Cmpi.rank == 0:
                    self.addCoefs(hash, m)
                    if Cmpi.size > 1: Cmpi.send(1, dest=1)
                else:
                    go = Cmpi.recv(source=Cmpi.rank-1)
                    self.addCoefs(hash, m)
                    if Cmpi.rank < Cmpi.size-1: Cmpi.send(Cmpi.rank+1, dest=Cmpi.rank+1)
                Cmpi.barrier()
            elif Cmpi.rank == 0 and hash >= raf:
                m = self.readSnaphot(hash)
                m = self.remesh(m, nv)
                self.addCoefs(hash, m)

    # Evaluate ROM from coordinates
    # IN: coords: POD coefficients (array of length K)
    # OUT: reconstructed mesh array
    def evalROM(self, coords):
        m = self.Phi @ coords
        m = m.reshape((3, m.size//3))
        msh = ['x,y,z', m, m.shape[1], 1, 1]
        return msh

    # Read coefficients from file
    # IN: hashcode: hash code of the snapshot
    # OUT: coordinates (coefficients) array
    def readCoefs(self, hashcode):
        import Converter.Distributed as Distributed
        nodes = Distributed.readNodesFromPaths(self.romFileName, ['CGNSTree/POD/%05d'%hashcode])
        coord = nodes[0][1]
        return coord

    # Rebuild samples from POD
    # IN: Phi: POD vectors matrix
    # IN: S: singular values
    # IN: Vt: transposed right singular vectors
    # OUT: rebuilt matrix from POD
    def rebuildF(self, Phi, S, Vt):
        # Convert S to a diagonal matrix
        Sigma = numpy.diag(S)
        # Multiply to get back A
        Fr = Phi @ Sigma @ Vt
        return Fr

#============================================================
class Driver:
    """Driver keeps parts."""
    def __init__(self):
        # all parts
        self.parts = {}

    # create a new part
    def Part(self, name, type="new"):
        """Create a new part of given type."""
        if type == "new":
            self.parts[name] = Part(name)
        else:
            mod = __import__("Roms.Parts."+type, fromlist=[type])
            self.parts[name] = mod.createPart(name)

        return self.parts[name]

    # Register a part in driver
    def registerPart(self, part):
        """Register a part in driver."""
        self.parts[part.name] = part

    # Update all parts
    def update(self):
        """Update all parts."""
        for k in self.parts: self.parts[k].update()

    # Print registered parts
    def print(self, shift=0):
        """Print registered part names."""
        for k in self.parts:
            print(" "*shift, "Part:", self.parts[k].name)
            self.parts[k].print(shift+4)

    # WriteCAD
    def writeCAD(self, fileName, format="fmt_step"):
        """Write all parts."""
        hook = OCC.createEmptyCAD(fileName, format)
        for k in self.parts:
            part = self.parts[k]
            for f in part.sketches:
                fh = part.sketches[f]
                if fh.hook is not None: hook = OCC.mergeCAD([hook, fh.hook])
            for f in part.surfaces:
                fh = part.surfaces[f]
                if fh.hook is not None: hook = OCC.mergeCAD([hook, fh.hook])
        OCC.writeCAD(hook, fileName, format)
        OCC.freeHook(hook)

    # Display an interactive GUI for given entity or part
    # IN: entity: Entity/Sketch/Surface object to visualize
    def plot(self, part=None, entity=None):
        """Trigger the GUI enabling interactive manipulation and visualization."""
        import CPlot.Tk as CTK
        (win, menu, file, tools) = CTK.minimal("Driver", mode=1)
        module = __import__("CPlot.apps.tkDriver", fromlist=['tkDriver'])
        CTK.TKMODULES["tkDriver"] = module
        tools.add_command(label="tkDriver", command=module.showApp)
        if part is None:
            k = list(self.parts.keys())
            if len(k) == 0: raise ValueError("plot: driver has no part.")
            part = self.parts[k[0]]
        if entity is None:
            k = list(part.sketches.keys())
            if len(k) == 0:
                k = list(part.surfaces.keys())
                if len(k) == 0:
                    raise ValueError("plot: part has no sketch and no surface.")
                else: entity = part.surfaces[k[0]]
            else:
                entity = part.sketches[k[0]]
        module.setDriver(self, part, entity)
        module.createApp(win)
        module.showApp()
        win.deiconify(); win.focus_set()
        win.mainloop()

    # Dump the 3 views front.png, right.png, top.png
    def writeImages(self):
        """Write 3 images, one for each view (front, right, top)."""
        k = list(self.parts.keys())
        if len(k) == 0: raise ValueError("plot: driver has no part.")
        out = []
        for k in self.parts:
            part = self.parts[k]
            for s in part.sketches:
                E = part.sketches[s]
                m = E.Mesh(method=0)
                out += m
            for s in part.surfaces:
                E = part.surfaces[s]
                m = E.Mesh(method=0)
                out += m
        if len(out) == 0: raise ValueError("plot: driver has no sketch nor surface.")
        writeImages__(out)

    # merge parts in one part, put all scalar, ... entities in one
    def mergeParts(self):
        """Merge parts in one part."""
        return None

    # activate a part (a supprimer)
    def activatePart(self, name):
        """Activate a part."""
        global PART
        if name in self.parts:
            PART = self.parts[name]
        else:
            self.parts = Part(name)

    # save part
    def savePart(self, name):
        """Save as part."""
        return None


#============================================================
# Global
DRIVER=Driver()
