# test Driver surfaces
import Roms.Driver as D

TEST = 'revolve1'

T1 = D.Part('test')

v1 = T1.Scalar('v1', 0.)
v1.range = [0., 5., 1.]

P1 = T1.Point('P1', (0,0,0))

P2 = T1.Point('P2', (0,0,0))
T1.Eq(P2.x, v1)

P3 = T1.Point('P3', (0,0,0))
T1.Eq(P3.x, v1)
T1.Eq(P3.y, v1*0.5)

P4 = T1.Point('P4', (0,0,0))
T1.Eq(P4.y, v1*0.5)

if TEST == 'loft1':
    # continuous loft with a single edge
    superellipse1 = T1.SuperEllipse('superellipse1', P2, v1, 1.)
    sketch1 = T1.Sketch('sketch1', [superellipse1])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), rotCenter=(0,0,0), rotAxis=(0,0,1), rotAngle=20.)

    sketch3 = sketch1.Copy('sketch3')
    sketch3.set(position=(0,0,4), rotCenter=(0,0,0), rotAxis=(0,0,1), rotAngle=40.)

    sketch4 = sketch1.Copy('sketch4')
    sketch4.set(position=(0,0,6), scaleCenter=(0,0,0), scaleFactor=0.5)

    sketch5 = sketch1.Copy('sketch5')
    sketch5.set(position=(0,0,8))

    surface1 = T1.Loft('surface1', [sketch1,sketch2,sketch3,sketch4,sketch5])

    surface2 = surface1.Copy('surface2')
    surface2.set(position=(3,0,0))

elif TEST == 'loft2':
    # continuous loft with a sketch of 4 edges
    #line1 = T1.Line('line1', P1, P2)
    #line2 = T1.Line('line2', P2, P3)
    #line3 = T1.Line('line3', P3, P4)
    #line4 = T1.Line('line4', P4, P1)
    line1 = T1.Spline1('line1', [P1, P2]) # gordon needs spline and not line
    line2 = T1.Spline1('line2', [P2, P3])
    line3 = T1.Spline1('line3', [P3, P4])
    line4 = T1.Spline1('line4', [P4, P1])

    sketch1 = T1.Sketch('sketch1', [line1,line2,line3,line4])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), rotCenter=(0,0,2), rotAxis=(0,0,1), rotAngle=20.)

    sketch3 = sketch1.Copy('sketch3')
    sketch3.set(position=(0,0,4), rotCenter=(0,0,4), rotAxis=(0,0,1), rotAngle=50.)

    surface1 = T1.Loft('surface1', [sketch1,sketch2,sketch3])

elif TEST == 'loft3':
    # continuous loft of two sketches with 1 edge
    superellipse1 = T1.SuperEllipse('superellipse1', P2, v1, 1.)
    sketch1 = T1.Sketch('sketch1', [superellipse1])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), rotCenter=(0,0,0), rotAxis=(0,0,1), rotAngle=20.)

    surface1 = T1.Loft('surface1', [sketch1,sketch2])

elif TEST == 'loft4':
    # continuous loft of two sketches with 4 edges
    line1 = T1.Line('line1', P1, P2)
    line2 = T1.Line('line2', P2, P3)
    line3 = T1.Line('line3', P3, P4)
    line4 = T1.Line('line4', P4, P1)
    sketch1 = T1.Sketch('sketch1', [line1,line2,line3,line4])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), rotCenter=(0,0,0), rotAxis=(0,0,1), rotAngle=v1)

    surface1 = T1.Loft('surface1', [sketch1,sketch2])

elif TEST == 'loft5':
    # continuous loft of two sketches with 2 edges
    spline1 = T1.Spline1('spline1', [P1,P2,P3,P4])
    spline2 = spline1.Symm(center=(0,0,0), plane='yz')
    sketch1 = T1.Sketch('sketch1', [spline1,spline2])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), scaleCenter=(0,0,0), scaleFactor=0.6)

    surface1 = T1.Loft('surface1', [sketch1,sketch2])

elif TEST == 'loft6':
    # continuous loft of two sketches with 1 circle
    circle1 = T1.Circle('circle1', (0,0,0), v1)
    sketch1 = T1.Sketch('sketch1', [circle1])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), scaleCenter=(0,0,0), scaleFactor=0.6)

    surface1 = T1.Loft('surface1', [sketch1,sketch2])

elif TEST == 'loft7':
    # linear loft of 3 sketches with 1 circle
    circle1 = T1.Circle('circle1', (0,0,0), v1)
    sketch1 = T1.Sketch('sketch1', [circle1])

    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,2), scaleCenter=(0,0,0), scaleFactor=0.6)

    sketch3 = sketch1.Copy('sketch3')
    sketch3.set(position=(0,0,4), scaleCenter=(0,0,0), scaleFactor=0.8)

    surface1 = T1.LoftSet('surface1', [sketch1,sketch2,sketch3])

elif TEST == 'loft8':
    # linear loft of 3 non-isomorphic sketches
    line1 = T1.Line('line1', P1, P2)
    line2 = T1.Line('line2', P2, P3)
    line3 = T1.Line('line3', P3, P4)
    line4 = T1.Line('line4', P4, P1)
    sketch1 = T1.Sketch('sketch1', [line1,line2,line3,line4])

    circle1 = T1.Circle('circle1', (0,0,0), v1)
    sketch2 = T1.Sketch('sketch2', [circle1])
    sketch2.set(position=(0,0,2), scaleCenter=(0,0,0), scaleFactor=0.6)

    sketch3 = sketch1.Copy('sketch3')
    sketch3.set(position=(0,0,4), scaleCenter=(0,0,0), scaleFactor=0.8)

    surface1 = T1.LoftSet('surface1', [sketch1,sketch2,sketch3])

elif TEST == 'extrude1':
    # extrude following vector
    line1 = T1.Line('line1', P1, P2)
    line2 = T1.Line('line2', P2, P3)
    line3 = T1.Line('line3', P3, P4)
    line4 = T1.Line('line4', P4, P1)
    sketch1 = T1.Sketch('sketch1', [line1,line2,line3,line4])

    surface1 = T1.Extrude('surface1', sketch1, vector=(0,0,1))

elif TEST == 'sweep1':
    # sweep following path
    line1 = T1.Line('line1', P1, P2)
    line2 = T1.Line('line2', P2, P3)
    line3 = T1.Line('line3', P3, P4)
    line4 = T1.Line('line4', P4, P1)
    sketch1 = T1.Sketch('sketch1', [line1,line2,line3,line4])

    spline1 = T1.Spline1('spline1', [(0,0,0), (0,0,1), (0,2,2)])
    sketch2 = T1.Sketch('sketch2', [spline1])

    surface1 = T1.Sweep('surface1', sketch1, sketch2)

elif TEST == 'union1':
    superellipse1 = T1.Ellipse('superellipse1', P2, v1, 1.)
    sketch1 = T1.Sketch('sketch1', [superellipse1])
    sketch2 = sketch1.Copy('sketch2')
    sketch2.set(position=(0,0,5))
    surface1 = T1.Loft('surface1', [sketch1,sketch2])

    superellipse2 = T1.Ellipse('superellipse2', P2, v1, 1.)
    sketch3 = T1.Sketch('sketch3', [superellipse2])
    sketch3.set(rotCenter=(0,0,0), rotAxis=(1,0,0), rotAngle=-90., position=(0,0,2))
    sketch4 = sketch3.Copy('sketch4')
    sketch4.set(rotCenter=(0,0,0), rotAxis=(1,0,0), rotAngle=-90., position=(0,5,2))
    surface2 = T1.Loft('surface2', [sketch3,sketch4])

    surface = T1.Union('surface', [surface1], [surface2])

elif TEST == 'fromcad1':
    # external cad
    import OCC
    hook = OCC.createEmptyCAD()
    OCC._addBox(hook, (0,0,0), 1., 1., 1.)
    surface1 = T1.FromCAD('surface1', hook=hook)
    surface2 = surface1.Copy('surface2')
    surface2.set(rotCenter=(0,0,0), rotAxis=(1,0,0), rotAngle=-45., position=(0,5,2))

elif TEST == 'revolve1':
    # revolve
    line1 = T1.Line('line1', P1, P2)
    line2 = T1.Line('line2', P2, P3)
    line3 = T1.Line('line3', P3, P4)
    line4 = T1.Line('line4', P4, P1)
    sketch1 = T1.Sketch('sketch1', [line1,line2,line3,line4])

    surface1 = T1.Revolve('surface1', sketch1, center=(0,-5.,0), axis=(1,0,0), angle=180.)

T1.solve()
T1.instantiate({'v1': 1.})
T1.writeCAD(TEST+'.step')

D.DRIVER.plot()
