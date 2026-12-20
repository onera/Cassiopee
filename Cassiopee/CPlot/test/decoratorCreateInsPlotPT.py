import Converter.PyTree as C
import Generator.PyTree as G
import CPlot.PyTree as CPlot
import CPlot.Decorator as Decorator

offscreen = 2
Decorator.setBatch(True)

def createImage(a, xlim, ylim, ppw=1000, filename=CPlot.decorator, offscreen=2):
    
    Decorator.set2DMode(xlim=xlim, ylim=ylim, zplane=0, ppw=ppw, offscreen=offscreen)

    CPlot.display(a, mode='Scalar', scalarField='F',
                isoScales=['F',25,0,2.0],
                colormap=24, # Jet colorbar
                export=filename)

    CPlot.finalizeExport(offscreen)

    return None

# create tree
N = 500
a = G.cart((-10, -5, 0.), (20./N, 10./N, 1.), (N+1, N+1, 1))
C._initVars(a, '{F} =  0.5*exp(-(({CoordinateX}-0.65)**2+({CoordinateY}-0.55)**2)/0.030)'
                   ' + 1.0*exp(-(({CoordinateX}-1.55)**2+({CoordinateY}+0.20)**2)/0.030)'
                   ' + 1.5*exp(-(({CoordinateX}+2.00)**2+({CoordinateY}-2.00)**2)/0.030)'
                   ' + 2.0*exp(-(({CoordinateX}-1.90)**2+({CoordinateY}-1.20)**2)/0.030)', isVectorized=True)

# create subplot
xlim, ylim = [-10, 10], [-5, 5]
createImage(a, xlim, ylim, ppw=1000, offscreen=offscreen)
fig, ax = Decorator.createSubPlot(box=True, xlim=xlim, ylim=ylim)

# create inset 1
xlim, ylim = [0.65-0.4, 0.65+0.4], [0.55-0.4, 0.55+0.4]
createImage(a, xlim, ylim, ppw=500, offscreen=offscreen)
ins1 = Decorator.createInsetPlot(fig, ax, box=True, xlim=xlim, ylim=ylim, size="20%", loc='bottom left', insetColor='white', insetLineWidth=1.5)

# create inset 2
xlim, ylim = [1.55-0.4, 1.55+0.4], [-0.20-0.4, -0.20+0.4]
createImage(a, xlim, ylim, ppw=500, offscreen=offscreen)
ins2 = Decorator.createInsetPlot(fig, ax, box=True, xlim=xlim, ylim=ylim, size="20%", loc='lower right', insetColor='white', insetLineWidth=1.5)

# create inset 3
xlim, ylim = [-2.00-0.4, -2.00+0.4], [2.00-0.4, 2.00+0.4]
createImage(a, xlim, ylim, ppw=500, offscreen=offscreen)
ins3 = Decorator.createInsetPlot(fig, ax, box=True, xlim=xlim, ylim=ylim, size="20%", loc='top left', insetColor='white', insetLineWidth=1.5)

# create inset 4
xlim, ylim = [1.90-0.4, 1.90+0.4], [1.20-0.4, 1.20+0.4]
createImage(a, xlim, ylim, ppw=500, offscreen=offscreen)
ins4 = Decorator.createInsetPlot(fig, ax, box=True, xlim=xlim, ylim=ylim, size="20%", loc='top right', insetColor='white', insetLineWidth=1.5)

# add text boxes in inset axes
bbox = dict(boxstyle='round, pad=0.4, rounding_size=0.5', ec='white', fc="black", linewidth=1.5)
for i, insLocal in enumerate([ins1, ins2, ins3, ins4]):
    insLocal.text(0.08, 0.92, 'Vortex %d'%(i+1), size=7, ha='left', va='top', color='white', bbox=bbox, weight='bold', transform=insLocal.transAxes)

Decorator.savefig('out.png', tightLayout=True, pad=0.1)

if offscreen == 2: import os; os._exit(0)