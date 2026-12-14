"""OpenCascade definition module.
"""
__version__ = "2026.11"

from . import occ

import Converter
import Transform
import Generator
import Geom
import KCore

__all__ = ['convertCAD2Arrays',
           'switch2UV', 'switch2UV2', '_scaleUV', '_unscaleUV',
           'meshSTRUCT', 'meshSTRUCT__', 'meshTRI', 'meshTRI__', 'meshTRIU__',
           'meshTRIHO', 'meshQUAD', 'meshQUAD__', 'meshQUADHO', 'meshQUADHO__',
           'ultimate', 'meshAllEdges', 'meshAllFacesTri', 'meshAllFacesStruct',
           'meshAllFacesTri', 'meshFaceWithMetric',
           'meshAllOCC', 'meshAllEdgesOCC', 'meshAllFacesTriOCC',
           'identifyTags__',
           'readCAD', 'writeCAD', 'createEmptyCAD', 'freeHook',
           'getNbEdges', 'getNbFaces', 'getFileAndFormat',
           'printOCAF', 'getFaceNameInOCAF', 'getEdgeNameInOCAF',
           'getFaceNos', 'getEdgeNos', 'getEdgesByFace',
           'getEdgeLength', 'getMinMaxEdgeLength',
           'getEdgeVertices', 'getFaceArea',
           'getFaceVolume', 'getFaceMassCenter', 'getBoundingBox',
           'checkFaceOverlap', 'queryEdge',
           '_translate', '_rotate', '_scale',
           '_fixShape', '_sewing', '_reverse', '_mergeEdges', '_splitFace',
           '_splitFaces', '_mergeFaces', '_trimFaces', '_untrimFaces',
           '_removeFaces', '_removeEdges', '_extractFaces',
           '_fillHole', '_addFillet', '_offset', 'mergeCAD', '_mergeCAD',
           '_splitEdge',
           '_addArc', '_addCircle', '_addEllipse',
           '_addSuperEllipse', '_addLine', '_addSpline',
           '_addSquare', '_addSquare2',
           '_addBox', '_addBox2', '_addSphere', '_addCylinder',
           '_addSplineSurface', '_addGordonSurface', '_addDomain',
           '_revolve', '_sweep', '_loft', '_boolean', '_booleanEdges',
           '_projectOnEdges', '_projectOnFaces']

# algo=0: Open Cascade mesher (chordal_error)
# algo=1: T3mesher algorithm (h, chordal_error, growth_ratio)
# algo=2: T3mesher algorithm (h, chordal_error, growth_ratio, merge_tol)
def convertCAD2Arrays(fileName, format=None,
                      h=0., chordal_err=0., growth_ratio=0.,
                      merge_tol=-1, algo=1, join=True):
    """Convert a CAD (IGES or STEP) file to arrays.
    Usage: a = convertCAD2Arrays(fileName, options)"""
    if format is None: format = Converter.convertExt2Format__(fileName)
    if algo == 0: # pure OCC
        if chordal_err == 0.: chordal_err = 1.
        a = occ.convertCAD2Arrays0(fileName, format, "None", "None", chordal_err)
        a = Generator.close(a)
    elif algo == 1: # OCC+T3Mesher
        a = occ.convertCAD2Arrays1(fileName, format, h, chordal_err, growth_ratio, join)
    else: # OCC+T3Mesher v2
        a = occ.convertCAD2Arrays2(fileName, format, h, chordal_err, growth_ratio, merge_tol, join)

    # if nothing is read, try to read as edges (suppose draft)
    if Converter.getNPts(a) == 0:
        if h == 0.: h = 1.e-2
        hook = occ.readCAD(fileName, format)
        a = occ.meshGlobalEdges(hook, h)
    return a

# switch uv to coordinates
# IN: edges: list of STRUCT/BAR/TRI arrays having x,y,z,u,v
# OUT: list of STRUCT/BAR/TRI arrays having uv in x,y and z=0
def switch2UV(edges):
    """Switch uv to coordinates."""
    out = []
    for e in edges:
        if len(e) == 5:
            ni = e[2]; nj = e[3]; nk = e[4]
            uv = Converter.array('x,y,z',ni,nj,nk)
        else:
            np = e[1].shape[1]
            ne = e[2].shape[1]
            uv = Converter.array('x,y,z',np,ne,e[3])
            uv[2][:,:] = e[2][:,:]

        uv[1][0,:] = e[1][3,:]
        uv[1][1,:] = e[1][4,:]
        uv[1][2,:] = 0.
        out.append(uv)
    return out

def switch2UV2(edges):
    """Switch uv to coordinates keeping uv field."""
    out = []
    for e in edges:
        ni = e[2]; nj = e[3]; nk = e[4]
        uv = Converter.array('x,y,z,u,v',ni,nj,nk)
        uv[1][0,:] = e[1][3,:]
        uv[1][1,:] = e[1][4,:]
        uv[1][2,:] = 0.
        uv[1][3,:] = e[1][3,:]
        uv[1][4,:] = e[1][4,:]
        out.append(uv)
    return out

# Scale u,v in [0,1]
# IN: edges: list of arrays
# IN: vu: name for u variable
# IN: vv: name for v variable
# scale variables vu and vv between 0 and 1
def _scaleUV(edges, vu='x', vv='y'):
    """Scale vu and vv in [0,1]."""
    umax = Converter.getMaxValue(edges, vu)
    umin = Converter.getMinValue(edges, vu)
    vmax = Converter.getMaxValue(edges, vv)
    vmin = Converter.getMinValue(edges, vv)
    du = max(umax-umin, 1.e-10); du = 1./du
    dv = max(vmax-vmin, 1.e-10); dv = 1./dv
    for e in edges:
        pu = KCore.isNamePresent(e, vu)
        pv = KCore.isNamePresent(e, vv)
        e[1][pu,:] = (e[1][pu,:]-umin)*du
        e[1][pv,:] = (e[1][pv,:]-vmin)*dv
    return (umin,umax,vmin,vmax)

# unscale u,v back
# IN: edges: list of arrays
# IN: T: min max of parameters as returned by scaleUV
def _unscaleUV(edges, T, vu='x', vv='y'):
    """Unscale vu and vv with given minmax."""
    (umin,umax,vmin,vmax) = T
    du = umax-umin
    dv = vmax-vmin
    for e in edges:
        pu = KCore.isNamePresent(e, vu)
        pv = KCore.isNamePresent(e, vv)
        e[1][pu,:] = e[1][pu,:]*du+umin
        e[1][pv,:] = e[1][pv,:]*dv+vmin
    return None

# Structured CAD mesher
# IN: N: the number of points for each patch boundary
def meshSTRUCT(fileName, format='fmt_iges', N=11):
    """Return a STRUCT discretisation of CAD."""
    hook = occ.readCAD(fileName, format)
    return meshSTRUCT__(hook, N)

# subfunction
# IN: hook: CAD hook
# IN: faceSubSet: a list of faces to mesh
# OUT: faceNo: keep the CAD face number for each zone
# OUT: one mesh per CAD face
def meshSTRUCT__(hook, N=11, faceSubset=None, faceNo=None):
    """Return a STRUCT discretisation of CAD."""
    nbFaces = occ.getNbFaces(hook)
    if faceSubset is None: flist = list(range(nbFaces))
    else: flist = faceSubset
    out = []
    for i in flist:
        # edges of face i
        edges = occ.meshEdgesByFace(hook, i+1, N, -1., -1.)
        #print("Face %d has %d edges."%(i+1,len(edges)))
        # edges in uv space
        edges = switch2UV(edges)
        # scale uv
        T = _scaleUV(edges)
        # force loop closure
        edges = Generator.close(edges, tol=1.e-6) # the weakness
        # TFI in uv space
        try:
            als = Generator.allTFI(edges)
            # unscale uv
            _unscaleUV(als, T)
            for a in als:
                # evaluation on CAD
                o = occ.evalFace(hook, a, i+1)
                out.append(o)
                if faceNo is not None: faceNo.append(i+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, "edgesOfFace%03d.plt"%(i+1))
    return out

# Non-structured TRI CAD mesher
# IN: N: number of points for each face boundary, discarded if < 0
# IN: hmax: mesh step, discarded if < 0
# IN: order: output mesh order
def meshTRI(fileName, format="fmt_step", N=11, hmax=-1., order=1):
    hook = occ.readCAD(fileName, format)
    return meshTRI__(hook, N, hmax)

# subfunction
# IN: hook: CAD hook
# IN: faceSubSet: a list of faces to mesh
# OUT: faceNo: keep the CAD face number for each zone
# OUT: one mesh per CAD face
def meshTRI__(hook, N=11, hmax=-1., hausd=-1., order=1, faceSubset=None, faceNo=None):
    """Return a TRI discretisation of CAD."""
    if hmax > 0 and hausd > 0: out = meshTRIH2__(hook, hmax, hausd, order, faceSubset, faceNo)
    elif hmax > 0 or hausd > 0: out = meshTRIH__(hook, hmax, hausd, order, faceSubset, faceNo)
    else: out = meshTRIN__(hook, N, order, faceSubset, faceNo)
    return out

# reorder edges by face so TRI mesher can mesh the area between
# interior edges are numbered in the opposite direction of the exterior edge
# limitation: only one level of edge in the exterior edge
def reorderEdgesByFace__(edges):
    import Post
    import KCore.Vector as Vector
    from operator import itemgetter, attrgetter
    splitEdges = Transform.splitConnexity(edges)
    if len(splitEdges) == 1:
        print("== Single closed curve")
        return edges
    print("== Multiple closed curves")
    # sorts edges by enclosed surface
    sortedEdges = []
    for c, e in enumerate(splitEdges):
        #e = Converter.convertBAR2Struct(e)
        #e = Transform.reorder(e, (1,2,3))
        a = Generator.close(e, tol=1.e-4)
        try:
            a = Generator.T3mesher2D(e, triangulateOnly=1) # must not fail!
            v = Generator.getVolumeMap(a)
            surf = Post.integ([a], [v], [])[0]
            #n = Generator.getNormalMap(a)
            #nz = Converter.getMaxValue(n, 'sz')
            #connect = a[2]
            ## the 3 points of the first triangle
            #ind0 = connect[0,0]
            #ind1 = connect[1,0]
            #ind2 = connect[2,0]
            #print('index', ind0, ind1, ind2)
            #P0 = Converter.getValue(a, ind0-1)
            #P1 = Converter.getValue(a, ind1-1)
            #P2 = Converter.getValue(a, ind2-1)
            #tri = Geom.polyline([P0,P1,P2])
            #print('points', P0,P1,P2)
            #hook = Converter.createHook(es, function='nodes')
            #inds = Converter.identifyNodes(hook, tri)
            #print('in e', inds)
            #order = 1
            #if ind0 == inds[0]:
            #    if ind1 == inds[0]-1: order = -1
            #    elif ind1 == inds[0]+1: order = 1
            #elif ind0 == inds[1]:
            #    if ind1 == inds[1]-1: order = -1
            #    elif ind1 == inds[0]+1: order = 1
            #else: # ind0 = inds[2]
            #    if ind1 == inds[2]-1: order = -1
            #    elif ind1 == inds[2]+1: order = 1
            #print('order', order)
            nz = 1; order = 1
        except:
            print("Warning: finding the exterior edge failed.")
            surf = 0.; nz = 1.; order = 1
        sortedEdges.append((e, surf, nz, order))
    sorted(sortedEdges, key=itemgetter(1), reverse=True)
    for i in sortedEdges: print('surf', i[1], i[2])
    # reorder
    edgesOut = []
    for c, se in enumerate(sortedEdges):
        #b = se[0]
        b = Converter.convertBAR2Struct(se[0])
        PG = Generator.barycenter(b) # must be in curve
        P0 = Converter.getValue(b, 0)
        P1 = Converter.getValue(b, 1)
        P01 = Vector.sub(P1, P0)
        PG0 = Vector.sub(P0, PG)
        cross = Vector.cross(PG0, P01)[2]
        #print('cross', c, cross)
        #cross = se[3] # order
        if cross < 0 and c == 0:  # must be exterior curve
            b = Transform.reorder(b, (-1,2,3))
        elif cross > 0 and c != 0: # must be interior curves
            b = Transform.reorder(b, (-1,2,3))
        edgesOut.append(b)
    edgesOut = Converter.convertArray2Tetra(edgesOut)
    edgesOut = Transform.join(edgesOut)
    edgesOut = Generator.close(edgesOut, tol=1.e-6)
    return edgesOut

# mesh with constant N
def meshTRIN__(hook, N=11, order=1, faceSubset=None, faceNo=None):
    nbFaces = occ.getNbFaces(hook)
    if faceSubset is None: flist = list(range(nbFaces))
    else: flist = faceSubset
    out = []
    for i in flist:
        print("Meshing Face %d ========================================"%(i+1))
        # mesh edges of face i with N points and parameters
        edges = occ.meshEdgesByFace(hook, i+1, N, -1., -1.)
        # edges in uv space
        edges = switch2UV(edges)
        T = _scaleUV(edges)
        # force loop closure
        edges = Generator.close(edges, tol=1.e-4) # the weakness
        edges = Converter.convertArray2Tetra(edges)
        edges = Transform.join(edges)
        edges = Generator.close(edges, tol=1.e-6)
        edges = reorderEdgesByFace__(edges)
        try:
            a = Generator.T3mesher2D(edges, grading=1.)
            _unscaleUV([a], T)
            if order > 1: a = Converter.convertLO2HO(a, order=order)
            # evaluation on CAD
            o = occ.evalFace(hook, a, i+1)
            out.append(o)
            if faceNo is not None: faceNo.append(i+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, 'edgesOfFace%03d.plt'%(i+1))
    return out

# takes the Ue of edges from globalEdges
def meshTRIU__(hook, globalEdges, order=1, faceSubset=None, faceNo=None):
    nbFaces = occ.getNbFaces(hook)
    if faceSubset is None: flist = list(range(nbFaces))
    else: flist = faceSubset
    out = []
    for i in flist:
        # mesh edges of face i with the U of the edge
        edges = occ.meshEdgesByFace2(hook, i+1, globalEdges)
        # edges in uv space
        edges = switch2UV(edges)
        T = _scaleUV(edges)
        # force loop closure
        edges = Generator.close(edges, tol=1.e-4) # the weakness
        # Delaunay in uv space
        edges = Converter.convertArray2Tetra(edges)
        edges = Transform.join(edges)
        edges = Generator.close(edges, tol=1.e-6)
        try:
            a = Generator.T3mesher2D(edges, grading=1.)
            _unscaleUV([a], T)
            if order > 1: a = Converter.convertLO2HO(a, order=order)
            # evaluation on CAD
            o = occ.evalFace(hook, a, i+1)
            out.append(o)
            if faceNo is not None: faceNo.append(i+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, 'edgesOfFace%03d.plt'%(i+1))
    return out

# mesh with hmax or hausd
def meshTRIH__(hook, hmax=-1., hausd=-1, order=1, faceSubset=None, faceNo=None):
    nbFaces = occ.getNbFaces(hook)
    if faceSubset is None: flist = list(range(nbFaces))
    else: flist = faceSubset
    out = []
    for i in flist:
        # edges of face i meshed with hmax and parameters
        edges = occ.meshEdgesByFace(hook, i+1, -1, hmax, hausd)
        # edges in uv space
        edges = switch2UV(edges)
        T = _scaleUV(edges)
        edges = Generator.close(edges, tol=1.e-4) # the weakness
        edges = Converter.convertArray2Tetra(edges)
        edges = Transform.join(edges)
        edges = Generator.close(edges, tol=1.e-6)
        edges = reorderEdgesByFace__(edges)
        try:
            a = Generator.T3mesher2D(edges, grading=1.)
            _unscaleUV([a], T)
            if order > 1: a = Converter.convertLO2HO(a, order=order)
            # evaluation on CAD
            o = occ.evalFace(hook, a, i+1)
            out.append(o)
            if faceNo is not None: faceNo.append(i+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, 'edgesOfFace%03d.plt'%(i+1))

    return out

# using trimesh
def meshTRIH2__(hook, hmax=-1., hausd=-1, order=1, faceSubset=None, faceNo=None):
    nbFaces = occ.getNbFaces(hook)
    if faceSubset is None: flist = list(range(nbFaces))
    else: flist = faceSubset
    out = []
    for i in flist:
        edges = occ.meshEdgesByFace(hook, i+1, -1, hmax, hausd)
        _scaleUV(edges, vu='u', vv='v')
        edges = Converter.convertArray2Tetra(edges)
        edges = Transform.join(edges)
        edges = Generator.close(edges, tol=1.e-6)
        #edges = reorderEdgesByFace__(edges)
        try:
            #edges must contain coords + normalized uv to enter trimesh
            a = occ.trimesh(hook, edges, i+1, hmax, hausd, 0., 0)
            out.append(a)
            if faceNo is not None: faceNo.append(i+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, 'edgesOfFace%03d.plt'%(i+1))
    return out

def meshTRIHO(fileName, format="fmt_step", N=11):
    """Return a TRI HO discretisation of CAD."""
    a = convertCAD2Arrays(fileName, format,
                          h=0., chordal_err=0., growth_ratio=0.,
                          merge_tol=-1, algo=2)
    #a = meshTRI(fileName, format, N)
    hook = occ.readCAD(fileName, format)
    out = []
    for c, i in enumerate(a):
        print('Projection %d/%d'%(c,len(a)))
        b = Converter.convertLO2HO(i, order=2)
        occ.projectOnFaces(hook, b, None)
        out.append(b)
    return out

def meshQUADHO(fileName, format="fmt_step", N=11):
    """Return a QUAD HO discretisation of CAD."""
    hook = occ.readCAD(fileName, format)
    return meshQUADHO__(hook, N)

def meshQUADHO__(hook, N=11, faceSubset=None, faceNo=None):
    """Return a QUAD HO discretisation of CAD."""
    if faceNo is None: faceNo = []
    a = meshSTRUCT__(hook, N, faceSubset, faceNo)
    a = Converter.convertArray2Hexa(a)
    out = []
    for c, i in enumerate(a):
        print('Projection %d/%d'%(c,len(a)))
        b = Converter.convertLO2HO(i, order=2)
        occ.projectOnFaces(hook, b, [faceNo[c]])
        out.append(b)
    return out

def meshQUAD(fileName, format="fmt_step", N=11, order=1):
    """Return a QUAD discretisation of CAD."""
    hook = occ.readCAD(fileName, format)
    return meshQUAD__(hook, N, order)

def meshQUAD__(hook, N=11, order=1, faceSubset=None, faceNo=None):
    """Return a QUAD HO discretisation of CAD."""
    nbFaces = occ.getNbFaces(hook)
    if faceSubset is None: flist = list(range(nbFaces))
    else: flist = faceSubset
    out = []
    for i in flist:
        # edges of face i
        edges = occ.meshEdgesByFace(hook, i+1, N, -1., -1.)
        #print("Face %d has %d edges."%(i+1,len(edges)))
        # edges in uv space
        edges = switch2UV(edges)
        # scale uv
        T = _scaleUV(edges)
        # force loop closure
        edges = Generator.close(edges, tol=1.e-6) # the weakness
        # TFI in uv space
        try:
            als = Generator.allTFI(edges)
            # unscale uv
            _unscaleUV(als, T)
            als = Converter.convertArray2Hexa(als)
            if order > 1: als = Converter.convertLO2HO(als, order=order)
            for a in als:
                # evaluation on CAD
                o = occ.evalFace(hook, a, i+1)
                out.append(o)
                if faceNo is not None: faceNo.append(i+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, "edgesOfFace%03d.plt"%(i+1))
    return out

#===============================================================================
# the ultimate TRI regular mesher
# hmax on all edges, hmax in physical space
#===============================================================================

# enforce edges in face
def _enforceEdgesInFace(a, edges):
    xo = a[1] # array1
    c = 0
    for e in edges:
        xe = e[1]
        npts = xe.shape[1]-1
        xo[0, c:c+npts] = xe[0, 0:npts]
        xo[1, c:c+npts] = xe[1, 0:npts]
        xo[2, c:c+npts] = xe[2, 0:npts]
        #if xo.shape[0] == 5 and xe.shape[0] == 5:
        #    xo[3, c:c+npts] = xe[3, 0:npts]
        #    xo[4, c:c+npts] = xe[4, 0:npts]
        c += npts
    return None

# hmax: hmax on edges and in faces (constant)
# hausd: chordal error, not taken into account
def ultimate(hook, hmax, hausd=-1, metric=True):
    mesh = []
    FAILED1 = []; FAILED2 = []
    nbFaces = occ.getNbFaces(hook)

    for i in range(nbFaces):
        print('Meshing face %d ======================'%i)

        # meshing of Face edges (output by wire)
        wires = occ.meshEdgesByFace3(hook, i+1, hmax, hausd)

        # flat output of all edges
        #plat = []
        #for w in wires: plat += w
        #Converter.convertArrays2File(plat, '%03d_edgeXY.plt'%i)

        # join edges by wire (structured)
        edges = []
        for w in wires:
            e = Transform.join(w)
            edges.append(e)

        # save edges
        edgesSav = []
        for e in edges: edgesSav.append(Converter.copy(e))

        # TRIMESH METRIC TRY
        SUCCESS = False
        if metric:
            SUCCESS = meshFaceWithMetric(hook, i, edges, hmax, hausd, 1.1, False, mesh, FAILED1)

        if not SUCCESS: # TRIMESH sans metric
            edges = edgesSav
            meshFaceInUV(hook, i, edges, 1., mesh, FAILED2)

    FAIL1 = len(FAILED1)
    if FAIL1 == 0:
        print("METRIC SUCCESS = %d / %d"%(nbFaces, nbFaces))
    else:
        print("METRIC FAILURE = %d / %d"%(FAIL1, nbFaces))
        for f in FAILED1:
            print("METRIC FAILED on face = %03d_edgeUV.plt"%f)
    FAIL2 = len(FAILED2)
    if FAIL2 == 0:
        print("FINAL SUCCESS = %d / %d"%(nbFaces,nbFaces))
    else:
        print("FINAL FAILURE = %d / %d"%(FAIL2,nbFaces))
        for f in FAILED2:
            print("FINAL FAILED on face = %03d_edgeUV.plt"%f)

    return mesh

#=======================================================================================
# BACK AGAIN
#=======================================================================================

#===============================================================================
# TRI Mesh Face no i of CAD from parametrized edges
# IN: hook: cad hook
# IN: i: face number
# IN: edges structured one per wire
# IN: hmin/hmax/hausd: per face
# IN: close: if True, close mesh
# IN: aniso: if True, anisotropic mesher
#===============================================================================
def meshFaceWithMetric(hook, i, edges, hmin, hmax, hausd, close, aniso, mesh, FAILED):

    # save edges
    edgesSav = []
    for e in edges: edgesSav.append(Converter.copy(e))
    #_scaleUV(edgesSav, vu='u', vv='v')

    # must close in uv space
    edges = switch2UV2(edges)
    T = _scaleUV(edges)
    edges = Converter.convertArray2Tetra(edges)
    edges = Transform.join(edges)
    edges = Generator.close(edges, tol=1.e-10)
    _unscaleUV([edges], T)

    pt = edges[1]
    edges = occ.evalFace(hook, edges, i)
    edges = Converter.addVars(edges, ['u','v'])
    edges[1][3,:] = pt[3,:]
    edges[1][4,:] = pt[4,:]

    if edges[2].shape[1] == 0: return True # pass

    # removes collapsed edges
    #edges2 = Generator.close(edges, tol=1.e-6)

    # Scale UV of edges
    _scaleUV([edges], vu='u', vv='v')
    try:
        a = occ.trimesh(hook, edges, i, hmin, hmax, hausd, 1.1, aniso)
        _enforceEdgesInFace(a, edgesSav)
        if close:
            a = Generator.close(a, tol=1.e-10) # needed for periodic faces
        if occ.getFaceOrientation(hook, i) == 0:
            a = Transform.reorder(a, (-1,))
        _unscaleUV([a], T, vu='u', vv='v')
        mesh.append(a)
        SUCCESS = True
    except Exception as e:
        SUCCESS = False
        #edges = switch2UV(edges)
        Converter.convertArrays2File(edges, '%03d_edgeUV.plt'%i) # not really UV
        FAILED.append(i)

    return SUCCESS

# TRI mesh face regular in UV space
def meshFaceInUV(hook, i, edges, grading, close, mesh, FAILED):

    # save edges
    edgesSav = []
    for e in edges: edgesSav.append(Converter.copy(e))

    # Move edges to uv space
    edges = switch2UV(edges)
    T = _scaleUV(edges)
    edges = Converter.convertArray2Tetra(edges)
    edges = Transform.join(edges)

    # Mesh the face
    try:
        a = Generator.T3mesher2D(edges, grading=grading)
        _unscaleUV([a], T)
        o = occ.evalFace(hook, a, i)
        _enforceEdgesInFace(o, edgesSav)
        if close:
            a = Generator.close(a, tol=1.e-10) # needed for periodic faces
        if occ.getFaceOrientation(hook, i) == 0:
            o = Transform.reorder(o, (-1,))
        o = Converter.initVars(o, '{u}=0.')
        o = Converter.initVars(o, '{v}=0.')
        mesh.append(o)
        SUCCESS = True
    except Exception as e:
        SUCCESS = False
        Converter.convertArrays2File(edges, '%03d_edgeUV.plt'%i)
        FAILED.append(i)

    return SUCCESS

# pointed hat mesh face in UV space
def meshFaceWithPointedHat(hook, i, edges, close, mesh):

    # save edges
    #edgesSav = []
    #for e in edges: edgesSav.append(Converter.copy(e))

    # Move edges to uv space
    edges = switch2UV(edges)
    T = _scaleUV(edges)

    # Mesh the longest edge with pointedhat (no fail)
    lmax = -1.
    for e in edges:
        l = Geom.getLength(e)
        if l > lmax:
            lmax = l
            X = Generator.barycenter(e)
            a = Generator.pointedHat(e, X)

    a = Converter.convertArray2Tetra(a)
    a = Generator.close(a, tol=1.e-10)
    _unscaleUV([a], T)
    o = occ.evalFace(hook, a, i)
    #_enforceEdgesInFace(o, edgesSav)
    if close:
        a = Generator.close(a, tol=1.e-10) # needed for periodic faces
    if occ.getFaceOrientation(hook, i) == 0:
        o = Transform.reorder(o, (-1,))
    o = Converter.initVars(o, '{u}=0.')
    o = Converter.initVars(o, '{v}=0.')

    mesh.append(o)

    return True

# mesh all CAD edges with hmin, hmax, hausd
def meshAllEdges(hook, hmin, hmax, hausd, N, edgeList=None, order=1):
    """Mesh all CAD edges with hmin, hmax, hausd."""
    if edgeList is None:
        nbEdges = occ.getNbEdges(hook)
        edgeList = range(1, nbEdges+1)
    dedges = []
    for i in edgeList:
        e = occ.meshOneEdge(hook, i, hmin, hmax, hausd, N, None)
        dedges.append(e)
    dedges = Generator.zip(dedges, tol=hmin/100.) # safe and necessary for corner/seam points
    dedges = regularizeEdges(hook, dedges, 1.e-7)
    #if order > 1:
    #    dedges = switch2UV(dedges)
    #    for i, e in enumerate(dedges):
    #        e = Converter.convertLO2HO(e, order=order)
    #        dedges[i] = occ.evalEdge(hook, e, i+1)
    return dedges

# regularize edges
# IN: edges: meshed edges
def regularizeEdges(hook, edges, tol=1.e-12):
    import KCore.Vector as Vector
    # get extreme points and h
    Pe = {}
    for c, e in enumerate(edges):
        P1 = Converter.getValue(e, 0)
        P2 = Converter.getValue(e, -1)
        ne = Converter.getNPts(e)
        if ne == 2:
            h1 = Vector.sub(P1, P2)
            h1 = Vector.norm(h1)
            h2 = h1
        elif ne >= 3:
            P1b = Converter.getValue(e, 1)
            h1 = Vector.sub(P1, P1b)
            h1 = Vector.norm(h1)
            P2b = Converter.getValue(e, -2)
            h2 = Vector.sub(P2, P2b)
            h2 = Vector.norm(h2)
        Pe[c] = (P1, h1, P2, h2)
    nbEdges = len(edges)
    for c in range(nbEdges):
        #print(f"examining edge {c+1}")
        edge = edges[c]
        if KCore.isNamePresent(edge, 'CoordinateX') != -1:
            edge2 = Converter.extractVars(edge, ['CoordinateX','CoordinateY','CoordinateZ'])
        else:
            edge2 = Converter.extractVars(edge, ['x','y','z'])
        Pe1 = Pe[c]
        # left side of edge
        hmin1 = Pe1[1]
        for d in range(nbEdges):
            Pe2 = Pe[d]
            if c != d:
                d1 = Vector.sub(Pe1[0], Pe2[0])
                d1 = Vector.norm(d1)
                if d1 < tol:
                    hmin1 = min(hmin1, Pe2[1])
                    #print(f"is connected to {d+1} with h={Pe2[1]}")
                d2 = Vector.sub(Pe1[0], Pe2[2])
                d2 = Vector.norm(d2)
                if d2 < tol:
                    hmin1 = min(hmin1, Pe2[3])
                    #print(f"is connected to {d+1} with h={Pe2[3]}")

        # right side of edge
        hmin2 = Pe1[3]
        for d in range(nbEdges):
            Pe2 = Pe[d]
            if c != d:
                d1 = Vector.sub(Pe1[2], Pe2[0])
                d1 = Vector.norm(d1)
                if d1 < tol:
                    hmin2 = min(hmin2, Pe2[1])
                    #print(f"is connected to {d+1} with h={Pe2[1]}")

                d2 = Vector.sub(Pe1[2], Pe2[2])
                d2 = Vector.norm(d2)
                if d2 < tol:
                    hmin2 = min(hmin2, Pe2[3])
                    #print(f"is connected to {d+1} with h={Pe2[3]}")

        # by refine
        #factor = -1
        #if hmin1 < 0.9*Pe1[1]: # remesh
        #    factor = Pe1[1]/hmin1
        #    factor = max(factor, 3.0)
        #if hmin2 < 0.9*Pe1[3]: # remesh
        #    factor = max(factor, Pe1[3]/hmin2)
        #    factor = max(factor, 3.0)
        #if factor > 0:
        #    print("remeshing", factor)
        #    edge2 = Generator.refine(edge2, factor, 1)
        #    edge2 = Geom.getCurvilinearAbscissa(edge2)
        #    edge2 = occ.meshOneEdge(hook, c+1, -1, -1, -1, -1, edge2)
        #    edges[c] = edge2

        # by geometric remeshing
        factor = -1
        if hmin1 < 0.9*Pe1[1]:
            hmin1 = max(hmin1, Pe1[1]/3.0) # limiteur
            npts = Converter.getNPts(edge2)
            if npts > 2:
                b1 = Transform.subzone(edge2, (1,1,1), (npts//2+1,1,1))
                b2 = Transform.subzone(edge2, (npts//2+1,1,1), (-1,1,1))
                #print(Converter.getNPts(edge2), Converter.getNPts(b1), Converter.getNPts(b2))
                P4 = Converter.getValue(b2, 0)
                P5 = Converter.getValue(b2, 1)
                h = Vector.sub(P4, P5)
                h = Vector.norm(h)
                L = Geom.getLength(b1)
                if L < hmin1+h: h = 0.7*h
                #print(hmin1, h, L)
                if hmin1 > 1.e-12 and h > 1.e-12 and L > hmin1+h:
                    d = Geom.distrib2(b1, hmin1, h, algo=1)
                    d = Geom.getDistribution(d)
                    b1 = Generator.map(b1, d, dir=1)
                    edge2 = Transform.join(b1, b2)
                    factor = 1

        if hmin2 < 0.9*Pe1[3]:
            hmin2 = max(hmin2, Pe1[3]/3.0) # limiteur
            npts = Converter.getNPts(edge2)
            if npts > 2:
                b1 = Transform.subzone(edge2, (1,1,1), (npts//2+1,1,1))
                b2 = Transform.subzone(edge2, (npts//2+1,1,1), (-1,1,1))
                #print(Converter.getNPts(edge2), Converter.getNPts(b1), Converter.getNPts(b2))
                P4 = Converter.getValue(b1, -1)
                P5 = Converter.getValue(b1, -2)
                h = Vector.sub(P4, P5)
                h = Vector.norm(h)
                L = Geom.getLength(b2)
                if L < hmin1+h: h = 0.7*h
                #print(hmin2, h, L)
                if h > 1.e-12 and h > 1.e-12 and L > hmin2+h:
                    d = Geom.distrib2(b2, h, hmin2, algo=1)
                    d = Geom.getDistribution(d)
                    b2 = Generator.map(b2, d, dir=1)
                    edge2 = Transform.join(b1, b2)
                    factor = 1

        if factor > 0:
            #print(f"remeshing edge {c+1}")
            edge2 = Geom.getCurvilinearAbscissa(edge2)
            edge2 = occ.meshOneEdge(hook, c+1, -1, -1, -1, -1, edge2)
            # check edge2 is ok
            #P0 = Converter.getValue(edge2, 0)
            #P1 = Converter.getValue(edge2, 1)
            #h1 = Vector.sub(P0, P1)
            #h1 = Vector.norm(h1)
            #P2 = Converter.getValue(edge2, -1)
            #P3 = Converter.getValue(edge2, -2)
            #h2 = Vector.sub(P2, P3)
            #h2 = Vector.norm(h2)
            #if hmin1 < 0.9*Pe1[1]: print("final1", h1, hmin1)
            #if hmin2 < 0.9*Pe1[3]: print("final2", h2, hmin2)
            edges[c] = edge2

    return edges

#=================================================================
# mesh TRI given CAD faces from discrete edges U + hList
# IN: hook: hook of cad
# IN: hmax: hmax size
# IN: hausd: hausd size
# IN: dedges: list of all discretized edges (all CAD edges)
# IN: metric: if True use metric else mesh in uv
# IN: faceList: list of faces to mesh (start 1)
# IN: hList: list of (hmin, hmax, hausd) for each face to mesh
# IN: close: if true, close meshes
# IN: aniso: if true, anisotropic mesher
#==================================================================
def meshAllFacesTri(hook, dedges, metric=True, faceList=[], hList=[], close=True, aniso=False, order=1):
    nbFaces = len(faceList)
    FAILED1 = []; FAILED2 = []; dfaces = []
    for c, i in enumerate(faceList):

        print("========== face %d / %d ==========="%(i,nbFaces))

        wires = occ.meshEdgesOfFace(hook, i, dedges)

        # join edges by wire (structured)
        edges = []
        for w in wires:
            e = Transform.join(w)
            if e != []: edges.append(e)

        # save edges
        edgesSav = []
        for e in edges: edgesSav.append(Converter.copy(e))

        # TRIMESH METRIC TRY
        SUCCESS = False
        if metric:
            hsize = hList[c]
            SUCCESS = meshFaceWithMetric(hook, i, edges, hsize[0], hsize[1], hsize[2], close, aniso, dfaces, FAILED1)

        if not SUCCESS: # TRIMESH without metric
            edges = edgesSav
            if abs(hsize[1]-hsize[0]) < 1.e-6: grading = 1.
            else: grading = 1.2
            SUCCESS = meshFaceInUV(hook, i, edges, grading, close, dfaces, FAILED2)

        if not SUCCESS: # pointed hat
            edges = edgesSav
            #dfaces.append(None)
            SUCCESS = meshFaceWithPointedHat(hook, i, edges, close, dfaces)

    if order > 1:
        dfaces = switch2UV(dfaces)
        for i, f in enumerate(dfaces):
            f = Converter.convertLO2HO(f, order=order)
            dfaces[i] = occ.evalFace(hook, f, i+1)

    FAIL1 = len(FAILED1)
    if FAIL1 == 0:
        print("METRIC SUCCESS = %d / %d"%(nbFaces, nbFaces))
    else:
        print("METRIC FAILURE = %d / %d"%(FAIL1, nbFaces))
        for f in FAILED1:
            print("METRIC FAILED on face = %03d_edgeUV.plt"%f)
    FAIL2 = len(FAILED2)
    if FAIL2 == 0:
        print("FINAL SUCCESS = %d / %d"%(nbFaces,nbFaces))
    else:
        print("FINAL FAILURE = %d / %d"%(FAIL2,nbFaces))
        for f in FAILED2:
            print("FINAL FAILED on face = %03d_edgeUV.plt"%f)

    return dfaces

#==================================================================
# mesh STRUCT given CAD faces from discrete edges U
#==================================================================
def meshAllFacesStruct(hook, dedges, faceList=[]):
    nbFaces = len(faceList)
    FAILED1 = []; dfaces = []
    nloct = []; nofacet = [] # number of grids for face c; face number
    for c, i in enumerate(faceList):

        print("========== face %d / %d ==========="%(i,nbFaces))

        wires = occ.meshEdgesOfFace(hook, i, dedges)
        edges = wires[0] # only first for now

        SUCCESS = False
        edges = switch2UV(edges)
        # scale uv
        T = _scaleUV(edges)
        # force loop closure
        #edges = Generator.close(edges, tol=1.e-6) # the weakness
        # TFI in uv space
        try:
            als = Generator.allTFI(edges)
            # unscale uv
            _unscaleUV(als, T)
            for c, a in enumerate(als):
                # evaluation on CAD
                o = occ.evalFace(hook, a, i)
                dfaces.append(o)
                nofacet.append(i)
                nloct.append(c+1)
        except Exception as e:
            print(str(e))
            Converter.convertArrays2File(edges, "edgesOfFace%03d.plt"%i)
            FAILED1.append(i)
            dfaces.append(None)
            nofacet.append(i)
            nloct.append(0)

    FAIL1 = len(FAILED1)
    if FAIL1 == 0:
        print("STRUCT SUCCESS = %d / %d"%(nbFaces, nbFaces))
    else:
        print("STRUCT FAILURE = %d / %d"%(FAIL1, nbFaces))
        for f in FAILED1:
            print("STRUCT FAILED on face = %03d_edgeUV.plt"%f)

    return dfaces, nloct, nofacet

#===============================================
# mesh using OCC mesher (anisotropic, only hausd)
#===============================================
def meshAllOCC(hook, hausd, angularDeflection=28.):
    """Mesh edges and faces with OCC."""
    ret = occ.occmesh(hook, hausd, angularDeflection)
    dedges = ret[0]
    dfaces = ret[1]
    return dedges, dfaces

def meshAllEdgesOCC(hook, hausd, angularDeflection=28.):
    """Mesh edges with OCC."""
    ret = occ.occmesh(hook, hausd, angularDeflection)
    return ret[0]

def meshAllFacesTriOCC(hook, hausd, angularDeflection=28.):
    """Mesh faces with OCC."""
    ret = occ.occmesh(hook, hausd, angularDeflection)
    return ret[1]

#=============================================================================
# CAD information
#=============================================================================

# Return the number of edges in CAD hook
def getNbEdges(hook):
    """Return the number of edges in CAD hook."""
    return occ.getNbEdges(hook)

# Return the number of faces in CAD hook
def getNbFaces(hook):
    """Return the number of faces in CAD hook."""
    return occ.getNbFaces(hook)

# Return the file and format used to load CAD in hook
def getFileAndFormat(hook):
    """Return file and format of associated CAD file."""
    return occ.getFileAndFormat(hook)

# identify tag component
def identifyTags__(a):
    return occ.identifyTags(a)

# print OCAF document
def printOCAF(hook):
    """Print OCAF document."""
    occ.printOCAF(hook)

def getFaceNameInOCAF(hook):
    """Return all face labels in OCAF."""
    return occ.getFaceNameInOCAF2(hook)

def getEdgeNameInOCAF(hook):
    """Return all edge labels in OCAF."""
    return occ.getEdgeNameInOCAF2(hook)

def getFaceNos(hook, labelName):
    """Return face nos for a label."""
    return occ.getFaceNos(hook, labelName)

def getEdgeNos(hook, labelName):
    """Return edge nos for a label."""
    return occ.getEdgeNos(hook, labelName)

# internal function to get the faceList
# when faceList is a label name or a list of label names
def getFaceList__(hook, faceList):
    if faceList is not None:
        if isinstance(faceList, str):
            faceList = getFaceNos(hook, faceList)
            return faceList
        if isinstance(faceList, list):
            if len(faceList) > 0 and isinstance(faceList[0], str):
                out = []
                for f in faceList: out += getFaceNos(hook, f)
                return out
    return faceList

# internal function to get the edgeList
# when edgeList is a label name or a list of label names
def getEdgeList__(hook, edgeList):
    if edgeList is not None:
        if isinstance(edgeList, str):
            edgeList = getEdgeNos(hook, edgeList)
            return edgeList
        if isinstance(edgeList, list):
            if len(edgeList) > 0 and isinstance(edgeList[0], str):
                out = []
                for f in edgeList: out += getEdgeNos(hook, f)
                return out
    return edgeList

# Return the edge no for a given face
def getEdgesByFace(hook, noface):
    edgeNo = occ.getEdgeNoByFace(hook, noface)
    return edgeNo

# Return the area of specified faces
def getFaceArea(hook, faceList=None):
    """Return the area of given faces."""
    faceList = getFaceList__(hook, faceList)
    return occ.getFaceArea(hook, faceList)

def getFaceVolume(hook, faceList=None):
    """Return the volume of given closed faces."""
    faceList = getFaceList__(hook, faceList)
    return occ.getFaceVolume(hook, faceList)

def getFaceMassCenter(hook, faceList=None):
    """Return the center of mass of given closed faces."""
    faceList = getFaceList__(hook, faceList)
    return occ.getFaceMassCenter(hook, faceList)

# Return the bounding box of specified faces
def getBoundingBox(hook, faceList=None):
    """Return the bounding box of given faces."""
    faceList = getFaceList__(hook, faceList)
    return occ.getBoundingBox(hook, faceList)

# Return the length of edges
def getEdgeLength(hook, edgeList=None):
    """Return the length by edges."""
    edgeList = getEdgeList__(hook, edgeList)
    return occ.getEdgeLength(hook, edgeList)

# Return the min and max edge length by faces
def getMinMaxEdgeLength(hook, faceList=None):
    """Return the min and max edge length by faces."""
    faceList = getFaceList__(hook, faceList)
    return occ.getMinMaxEdgeLength(hook, faceList)

# Return the extremal points of edge with mid point
def getEdgeVertices(hook, edgeList=None):
    """Return the min and max edge length by faces."""
    edgeList = getEdgeList__(hook, edgeList)
    return occ.getEdgeVertices(hook, edgeList)


# Check if face overlaps
def checkFaceOverlap(hook, face1, face2, tol=1.e-12):
    """Check if two faces overlap."""
    return occ.checkFaceOverlap(hook, face1, face2, tol)

# Return data dict for edge
def queryEdge(hook, no):
    """Query edge data."""
    return occ.queryEdge(hook, no)

#=============================================================================
# CAD modeling
#=============================================================================
# add an arc
def _addArc(hook, P1, P2, P3, name='arc'):
    """Add an arc to hook."""
    occ.addArc(hook, P1, P2, P3, name)
    return None

# add a circle
def _addCircle(hook, C, axis, R, makeFace=False, name='circle'):
    """Add a circle to hook."""
    occ.addCircle(hook, C, axis, R, makeFace, name)
    return None

# add an ellipse
def _addEllipse(hook, C, axis, R1, R2, makeFace=False, name='ellipse'):
    """Add an ellipse to hook."""
    occ.addEllipse(hook, C, axis, R1, R2, makeFace, name)
    return None

# add a super ellipse
def _addSuperEllipse(hook, C, R1, R2, n=4, samples=36, makeFace=False, name='superellipse'):
    """Add a super ellipse to hook."""
    occ.addSuperEllipse(hook, C, R1, R2, n, samples, makeFace, name)
    return None

# add a line
def _addLine(hook, P1, P2, name='line'):
    """Add a line to hook."""
    occ.addLine(hook, P1, P2, name)
    return None

# add a square
def _addSquare(hook, P0, width, height, makeFace=False, name='square'):
    """Add a square to hook."""
    occ.addSquare(hook, P0, width, height, makeFace, name)
    return None

# add a square
def _addSquare2(hook, P1, P2, P3, P4, makeFace=False, name='square'):
    """Add a square to hook."""
    occ.addSquare2(hook, P1, P2, P3, P4, makeFace, name)
    return None

# add spline curve
def _addSpline(hook, Points, method, degree, name='spline'):
    """Add a spline to hook."""
    occ.addSpline(hook, Points, method, degree, name)
    return None

# add a box
def _addBox(hook, P0, width, height, depth, reverse=False, name='box'):
    """Add a box to hook."""
    occ.addBox(hook, P0, width, height, depth, reverse, name)
    return None

# add a box
def _addBox2(hook, P1, P2, P3, P4, P5, P6, P7, P8, name='box2'):
    """Add a box to hook."""
    occ.addBox2(hook, P1, P2, P3, P4, P5, P6, P7, P8, name)
    return None

# add a sphere
def _addSphere(hook, C, R, reverse=False, name='sphere'):
    """Add a sphere to hook."""
    occ.addSphere(hook, C, R, reverse, name)
    return None

# add a cylinder
def _addCylinder(hook, C, axis, R, H, name='cylinder'):
    """Add a cylinder to hook."""
    occ.addCylinder(hook, C, axis, R, H, name)
    return None

# add a spline surface
def _addSplineSurface(hook, points, degree, name='spline'):
    """Add a spline surface to hook."""
    occ.addSplineSurface(hook, points, 2, degree, name)
    return None

# add a gordon surface
def _addGordonSurface(hook, ucurves, vcurves, name='gordon'):
    """Add a Gordon surface to hook."""
    occ.addGordonSurface(hook, ucurves, vcurves, name)
    return None

def _addDomain(hook, dfar=10., type="box", plane=None):
    """Add domain to hook."""
    # dfar
    if isinstance(dfar, list) and len(dfar) == 3:
        dfarx = dfar[0]; dfary = dfar[1]; dfarz = dfar[2]
    elif isinstance(dfar, tuple) and len(dfar) == 3:
        dfarx = dfar[0]; dfary = dfar[1]; dfarz = dfar[2]
    else:
        dfarx = dfar; dfary = dfar; dfarz = dfar
    # BBox on hook
    bb = getBoundingBox(hook)
    # add
    if type == "sphere":
        P0 = ((bb[3]+bb[0])*0.5, (bb[4]+bb[1])*0.5, (bb[5]+bb[2])*0.5)
        R = max(dfarx, dfary, dfarz)
        _addSphere(hook, P0, R, reverse=True)
    elif type == "box":
        P0 = (bb[0]-dfarx,bb[1]-dfary,bb[2]-dfarz)
        width = bb[3]-bb[0]+2*dfarx
        height = bb[4]-bb[1]+2*dfary
        depth = bb[5]-bb[2]+2*dfarz
        _addBox(hook, P0, width, height, depth, reverse=True)
    elif type == "half-sphere":
        if plane is None:
            raise ValueError('addDomain: requires plane for half-sphere.')

        P0 = [(bb[3]+bb[0])*0.5, (bb[4]+bb[1])*0.5, (bb[5]+bb[2])*0.5]
        R = max(dfarx, dfary, dfarz)
        if plane == 'xmin':
            P0[0] = bb[0]
            _translate(hook, (-1.e-8,0,0))
            hook2 = createEmptyCAD()
            _addSphere(hook2, P0, R)
            _addSquare2(hook2, (bb[0],P0[1]-R,P0[2]-R), (bb[0],P0[1]+R,P0[2]-R), (bb[0],P0[1]+R,P0[2]+R), (bb[0],P0[1]-R,P0[2]+R), makeFace=True)
            _trimFaces(hook2, [1], [2], mode=2, algo=1)
            _removeFaces(hook2, [2,4,5,7,8])
            _sewing(hook2, tol=1.e-7)
            _mergeFaces(hook2, [1,2]) # two faces left
            _mergeCAD([hook, hook2])
            freeHook(hook2)
            nf = getNbFaces(hook)
            _trimFaces(hook, [i for i in range(1,nf-1)], [nf-1], mode=1, algo=1)
            nf = getNbFaces(hook)
            _removeFaces(hook, [nf])
            _sewing(hook, tol=1.e-7)
        elif plane == 'ymin':
            P0[1] = bb[1]
            _translate(hook, (0,-1.e-8,0))
            hook2 = createEmptyCAD()
            _addSphere(hook2, P0, R)
            _addSquare2(hook2, (P0[0]-R,bb[1],P0[2]-R), (P0[0]+R,bb[1],P0[2]-R), (P0[0]+R,bb[1],P0[2]+R), (P0[0]-R,bb[1],P0[2]+R), makeFace=True)
            _trimFaces(hook2, [1], [2], mode=2, algo=1)
            _removeFaces(hook2, [2,3,4,6,7])
            _sewing(hook2, tol=1.e-7)
            #writeCAD(hook2, 'temp.step')
            _mergeCAD([hook, hook2])
            freeHook(hook2)
            nf = getNbFaces(hook)
            _trimFaces(hook, [i for i in range(1,nf-1)], [nf], mode=1, algo=1)
            nf = getNbFaces(hook)
            _removeFaces(hook, [nf])
            _sewing(hook, tol=1.e-7)
        else:
            raise ValueError('addDomain: unknown plane type.')
    elif type == "half-box":
        if plane is None:
            raise ValueError('addDomain: requires plane for half-box.')
        raise NotImplementedError('addDomain: not implemented for half-box.')
    return None

# revolve edges
def _revolve(hook, edges, C, axis, angle, name='revolve'):
    """Revolve edges to create surface."""
    edges = getEdgeList__(hook, edges)
    occ.revolve(hook, edges, C, axis, angle, name)

# sweep a set of edges with path edges
def _sweep(hook, profiles, paths, name='sweep'):
    """Sweep profiles along paths."""
    profiles = getEdgeList__(hook, profiles)
    paths = getEdgeList__(hook, paths)
    occ.sweep(hook, profiles, paths, name)

# loft a set of edges with guide edges
def _loft(hook, profiles, guides, name='loft'):
    """Loft profiles."""
    profiles = getEdgeList__(hook, profiles)
    guides = getEdgeList__(hook, guides)
    occ.loft(hook, profiles, guides, name)

# boolean operations for faces
def _boolean(hook, faces1, faces2, op=0, rev1=1, rev2=1):
    """Boolean operation on two surfaces."""
    faces1 = getFaceList__(hook, faces1)
    faces2 = getFaceList__(hook, faces2)
    occ.boolean(hook, faces1, faces2, op, rev1, rev2)

# boolean operation for edges
def _booleanEdges(hook, edges1, edges2, op=0):
    """Boolean operation on two wires."""
    edges1 = getEdgeList__(hook, edges1)
    edges2 = getFaceList__(hook, edges2)
    occ.booleanEdges(hook, edges1, edges2, op)

#=============================================================================
# CAD global operations
#=============================================================================

# read CAD and return CAD hook
def readCAD(fileName, format='fmt_step'):
    """Read CAD file and return a CAD hook."""
    h = occ.readCAD(fileName, format)
    return h

# create empty CAD and return CAD hook
def createEmptyCAD(fileName="None", format='fmt_step'):
    """Create an empty CAD."""
    h = occ.createEmptyCAD(fileName, format)
    return h

# write CAD to file
def writeCAD(hook, fileName, format='fmt_step'):
    """Write CAD file."""
    occ.writeCAD(hook, fileName, format)
    return None

# free the hook
def freeHook(hook):
    """Free hook."""
    occ.freeHook(hook)
    return None

# Translate of vector
def _translate(hook, vector, faceList=None):
    """Translate all or given faces."""
    faceList = getFaceList__(hook, faceList)
    occ.translate(hook, vector, faceList)
    return None

# Rotate
def _rotate(hook, Xc, axis, angle, faceList=None):
    """Rotate all or given faces."""
    faceList = getFaceList__(hook, faceList)
    occ.rotate(hook, Xc, axis, angle, faceList)
    return None

# Scale
def _scale(hook, factor, X, faceList=None):
    """Scale all or given faces."""
    faceList = getFaceList__(hook, faceList)
    occ.scale(hook, factor, X, faceList)
    return None

# fix shape, wire and unify edges and faces if possible
def _fixShape(hook, fixShape=0, fixWires=0, unifyEdges=0, unifyFaces=0,
              tol=1.e-6, linearDeflection=1.e-6, angularDeflection=1., faceList=None):
    """Fix shape, wires and unify them when possible."""
    occ.fixShape(hook, faceList, fixShape, fixWires, unifyEdges, unifyFaces,
                 tol, linearDeflection, angularDeflection)
    return None

# sew a set of faces
def _sewing(hook, tol=1.e-6, faceList=None):
    """Sew some faces (suppress redundant edges)."""
    faceList = getFaceList__(hook, faceList)
    occ.sewing(hook, tol, faceList)
    return None

# reverse a set of faces
def _reverse(hook, faceList=None, edgeList=None, method=1):
    """Reverse some faces."""
    faceList = getFaceList__(hook, faceList)
    edgeList = getEdgeList__(hook, edgeList)
    occ.reverse(hook, faceList, edgeList, method)
    return None

# add fillet from edges with given radius
def _addFillet(hook, edges, radius, new2OldEdgeMap=[], new2OldFaceMap=[]):
    """Add fillet on given edges."""
    occ.addFillet(hook, edges, radius, new2OldEdgeMap, new2OldFaceMap)
    return None

# offset surfce of given distance
def _offset(hook, distance, faceList=None):
    """Offset surface of given distance."""
    faceList = getFaceList__(hook, faceList)
    occ.offset(hook, distance, faceList)
    return None

# remove a set of faces
# edgeMap and faceMap are new2old maps
def _removeFaces(hook, faceList, new2OldEdgeMap=[], new2OldFaceMap=[]):
    """Remove given faces."""
    faceList = getFaceList__(hook, faceList)
    occ.removeFaces(hook, faceList, new2OldEdgeMap, new2OldFaceMap)
    return None

# remove edges
def _removeEdges(hook, edgeList):
    """Remove given edge."""
    edgeList = getEdgeList__(hook, edgeList)
    occ.removeEdges(hook, edgeList)
    return None

# extract a list of faces
def _extractFaces(hook, faceList):
    """Extract given faces."""
    faceList = getFaceList__(hook, faceList)
    occ.extractFaces(hook, faceList)
    return None

# fill hole from edges
# edges: edge list numbers (must be ordered)
def _fillHole(hook, edges, faceList=None, continuity=0, name="fill"):
    """Fill hole defined by close loop of edges."""
    faceList = getFaceList__(hook, faceList)
    occ.fillHole(hook, edges, faceList, continuity, name)
    return None

# merge faces if possible
def _mergeFaces(hook, faceList=None):
    """Merge some faces."""
    faceList = getFaceList__(hook, faceList)
    occ.mergeFaces(hook, faceList)
    return None

# merge edges if possible
def _mergeEdges(hook, edgeList=None):
    """Merge some edges."""
    edgeList = getEdgeList__(hook, edgeList)
    occ.mergeEdges(hook, edgeList)
    return None

# merge all hooks in one
def mergeCAD(hooks):
    """Merge CAD hooks in one new hook."""
    return occ.mergeCAD(hooks)

# merge all hooks in one
def _mergeCAD(hooks):
    """Merge CAD hooks in first hook."""
    occ._mergeCAD(hooks)
    return None

# trim a set of faces with another
# if mode=0, faces2 cut faces1
# if mode=1, faces1 cut faces2
# if mode=2, both cut
def _trimFaces(hook, faces1, faces2, mode=2, algo=0):
    """Trim a set of faces with another set of faces."""
    faces1 = getFaceList__(hook, faces1)
    faces2 = getFaceList__(hook, faces2)
    occ.trimFaces(hook, faces1, faces2, mode, algo)
    return None

# untrim faces
def _untrimFaces(hook, faceList):
    """Untrim a set of faces."""
    faceList = getFaceList__(hook, faceList)
    occ.untrimFaces(hook, faceList)
    return None

# split one face with a curve passing through two points
def _splitFace(hook, no, P0, P1):
    """Split one face with a straight curve passing through two points."""
    occ.splitFace(hook, no, P0, P1)
    return None

# split all faces to be less than area
def _splitFaces(hook, area):
    """Split all faces to be less than area."""
    occ.splitFaces(hook, area)
    return None

# split an edge at given param or point
def _splitEdge(hook, edgeNo, param=-999., P=(0,0,0)):
    """Split edge no at param or point P."""
    occ.splitEdge(hook, edgeNo, param, P)
    return None

# project arrays on edges
def _projectOnEdges(hook, a, edgeList=None):
    """Project arrays on CAD."""
    if isinstance(a[0], list):
        for i in a: occ.projectOnEdges(hook, i, edgeList)
    else:
        occ.projectOnEdges(hook, a, edgeList)
    return None

# project arrays on faces
def _projectOnFaces(hook, a, faceList=None):
    """Project arrays on CAD."""
    if isinstance(a[0], list):
        for i in a: occ.projectOnFaces(hook, i, faceList)
    else:
        occ.projectOnFaces(hook, a, faceList)
    return None
