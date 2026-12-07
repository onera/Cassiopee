import Converter.PyTree as C
import Converter.Mpi as Cmpi
import Transform.PyTree as T
import Converter.Internal as Internal
import Connector.PyTree as X
import Dist2Walls.PyTree as DTW
import Post.PyTree as P
import XCore.PyTree as XC
from . import PyTree as G
import os, numpy, math, time, copy

__TOL__ = 1.0e-9

#==================================================================
# Create a small extension at the symmetry/boundary planes marked in tb.
# Used for offset generation only. This is not an extrusion for the simulation.
#
# IN: 
#   tb (tree): geometry tree with planar zones marked by _addExtensionInfo
# OUT: 
#   tbExtSym (tree): geometry tree with the extended zones
#==================================================================
def createExtension(tb):
    """Create a small extension of the geometry tree at the symmetry plane."""
    
    # illustration:
    #    │││                    │││
    #    │││───────┐         ┌──│││───────┐
    #    │││ GEOM  │    -->  │  │││ GEOM  │
    #    │││───────┘         └──│││───────┘
    #    │││                    │││
    #     ↑                      ↑
    # Domain boundary        Domain boundary

    if Cmpi.master: print('getIBMInfo: creating automatic extension at symmetry plane', flush=True)

    tbExtSym = Internal.copyTree(tb)
    bases = Internal.getBases(tbExtSym)
    # do each base separately
    for bTmp in bases:
        saveZones2 = [] # new zones post extrusion to keep
        zoneNameRmv = [] # zones to Rmv
        zones = Internal.getZones(bTmp)
        for z in zones:
            n = Internal.getNodeFromName(z, 'isAddKplane')
            if n:
                tolLocalPlane = 100*__TOL__
                tolLocal = Internal.getNodeFromName(z, 'tolerancePlane')
                if tolLocal: tolLocalPlane = Internal.getValue(tolLocal)

                zoneNameRmv.append(z[0])
                directionNormal = Internal.getValue(n) # normal points in the - or + direction
                G._getNormalMap(z)

                # direction of the planar faces
                minval = C.getMinValue(z, 'GridCoordinates')
                maxval = C.getMaxValue(z, 'GridCoordinates')

                varName  = 'sx'
                varName2 = 'CoordinateX'
                if abs(maxval[1]-minval[1]) < tolLocalPlane:
                    varName = 'sy'
                    varName2 = 'CoordinateY'
                elif abs(maxval[2]-minval[2]) < tolLocalPlane:
                    varName = 'sz'
                    varName2 = 'CoordinateZ'

                minval = C.getMinValue(z, 'centers:%s'%varName)
                # reorder if : normals point + but extrudes in -1 or vice versa
                if minval > 0.0 and directionNormal == -1: T._reorder(z, (-1,))
                if minval < 0.0 and directionNormal ==  1: T._reorder(z, (-1,))

                # extrusion
                d = G.cart((0,0,0), (0.05,1,1),(4,1,1))
                b = G.addNormalLayers(z, d)

                # only keep the exterior faces & turn into BE
                b = C.convertArray2NGon(b)
                b = P.exteriorFaces(b)
                b = T.splitSharpEdges(b, 45.)
                b = T.breakElements(b)

                saveZones  = []  # keep the new planar face & extrusion - not the orignal planar face
                minvalOrig = C.getMinValue(z, '%s'%varName2)
                maxvalOrig = C.getMaxValue(z, '%s'%varName2)

                zonesb = Internal.getZones(b)
                for zb in zonesb:
                    minval = C.getMinValue(zb, '%s'%varName2)
                    maxval = C.getMaxValue(zb, '%s'%varName2)
                    if abs(maxval-maxvalOrig) > tolLocalPlane or abs(minval-minvalOrig) > tolLocalPlane: saveZones.append(zb) # save zones that are not superimposed on the orignal planar
                # convert the extruded faces QUAD -> Tri
                for zb in saveZones:
                    dim = Internal.getZoneDim(zb);
                    if dim[3]=='QUAD':
                        zb2 = C.convertArray2Tetra(zb); zb2[0] = zb2[0]+'quad2Tri'
                        saveZones2.append(zb2)
                    else:
                        zb[0] = zb[0]+'triShift'
                        saveZones2.append(zb)

        # add new zones - planar & extrusions
        for zb in saveZones2: Internal.addChild(bTmp, zb, pos=-1)

        # remove old zones - planar zones only
        for zoneNameTmp in zoneNameRmv:
            node = Internal.getNodeFromNameAndType(tbExtSym, zoneNameTmp, 'Zone_t')
            Internal._rmNode(tbExtSym, node)

    Internal._rmNodesFromType(tbExtSym, "FlowSolution_t")
    Internal._rmNodesFromType(tbExtSym, "UserDefinedData_t")

    return tbExtSym

#==================================================================
# Return the direction of the symmetry plane from tb.
#
# IN: 
#   tb (tree): geometry tree (symmetrized or not)
#   dim (2 or 3): problem dimension
# OUT: 
#   dir_sym (int): 0 if no symmetry plane, else 1 (xmin), 2 (ymin), 3 (zmin)
#==================================================================
def getSymmetryPlaneInfo(tb, dim=3):
    """Get the symmetry direction (if any)."""

    baseSYM = Internal.getNodesFromName1(tb, "SYM")
    dir_sym = 0
    if baseSYM:
        symplane = []
        for zsym in Internal.getZones(baseSYM):
            if C.getMaxValue(zsym,'centers:cellN') > 0.: symplane.append(zsym)
        [xmin, ymin, zmin, xmax, ymax, zmax] = G.bbox(symplane)
        if abs(xmax-xmin) < __TOL__:
            dir_sym=1;
        elif abs(ymax-ymin) < __TOL__:
            dir_sym=2;
        elif abs(zmax-zmin) < __TOL__ and dim == 3:
            dir_sym=3;
    return dir_sym

#==================================================================
# Mark the zones of tb to be automatically extended by createExtension.
# Adds the isAddKplane (and optional tolerancePlane) nodes in the zones.
#
# IN: 
#   tb (tree): geometry tree (modified in place)
#   dictExtension (dict): zone name -> extension direction (-1 or 1)
#   dictTolerance (dict, optional): zone name -> plane tolerance
# OUT: 
#   None
#==================================================================
def _addExtensionInfo(tb, dictExtension, dictTolerance=None):
    """Add extension info in the geometry tree at the symmetry plane based on dictExtension."""

    # example of the dictExtension - the value provided (-1, 1) correspond to
    # whether the extrusion is towards - or + direction
    # dictExtension = {
    #    "midplane": -1
    # }

    for i, zoneNameTmp in enumerate(dictExtension):
        node = Internal.getNodeFromNameAndType(tb, zoneNameTmp, 'Zone_t')
        Internal._createUniqueChild(node, '.Solver#define', 'UserDefinedData_t')
        n = Internal.getNodeFromName1(node, '.Solver#define')
        Internal._createUniqueChild(n, 'isAddKplane', 'DataArray_t', dictExtension[zoneNameTmp])
        if dictTolerance: Internal._createUniqueChild(n, 'tolerancePlane', 'DataArray_t', list(dictTolerance.values())[i])
    return None

#==================================================================
# Automatic offset generation for AMR mesh.
# Generate the offset surfaces around the bodies of tbWithBox (IBM & tbox).
# Computes the offset distances from vmins/snears/dfars.
#
# IN: 
#   tbWithBox (tree): geometry tree with refinement zones and boxes
#   nbases (int): number of bases (geometry + refinement boxes)
#   nboxes (int): number of refinement boxes (tbox bases)
#   dfars (list of float): farfield distance from the bodies (per base)
#   vmins (list of list of int): vmin (number of cells per direction) per level per base
#   snears (list of list of float): snear (minimum cell spacing) per zone per base
#   dim (2 or 3): problem dimension
#   opt (boolean): if True, coarsen the tb surface with mmgs to optimize distance field computation
#   tbExtSym (tree or None): geometry with local extension at the symmetry plane (created with createExtension())
#   blankCellsAlgo (str): blanking algorithm ('xray' or 'tri')
#   tCartIn (boolean): True if the background grid is an input Cartesian grid
#   verbose (int): verbosity level (0: no print, 1: print intermediate step info, 2: print debug info)
# OUT: 
#   toffset (tree): offset surfaces
#==================================================================
def _cleanOffset__(offset, verbose=0):
    # Get estimates of the edges of the surface mesh
    a = G.bboxOfCells(offset)
    values2print = []
    for var in ['x', 'y', 'z']:
        C._initVars(a, '{centers:edge_%s}=abs({centers:%smax}-{centers:%smin})'%(var, var, var))
        C._initVars(a, '{centers:edge_%s}=({centers:edge_%s}>%g)*{centers:edge_%s}'%(var, var, __TOL__, var))
        for z in Internal.getZones(a):
            val = Internal.getNodeFromName(z, 'edge_'+var)[1]
            positive = val[val > __TOL__]
            if positive.any(): values2print.append([positive.mean(), positive.min(), positive.max()])
    minVal = numpy.array(values2print[:3])[:,1]
    meanVal = numpy.array(values2print[:3])[:,0]
    closeVal = max(0.975 * minVal.mean() + 0.025 * meanVal.mean(), 1.e-6) # 0.975 & 0.025 are partially 'arbitrary' - TODO: better choice of weights
    if Cmpi.master and verbose > 1: print('generateOffsetIBM: close offset with tolerance = %g'%closeVal, flush=True)
    Internal._rmNodesFromType(offset, "FlowSolution_t")
    Internal._rmNodesFromType(offset, "UserDefinedData_t")
    G._close(offset, tol=closeVal)
    return None

def _autoRemeshGeom__(tb, verbose=0):
    for baseLocal in Internal.getBases(tb):
        zones = Internal.getZones(baseLocal)
        zones = C.convertArray2Tetra(zones)
        z = T.join(zones)
        bbz = G.bbox(z)
        # [TODO] this needs to be related to the hmin
        # hausd is a length and must be adapted to the dimensions of each case
        hausd = max(bbz[3]-bbz[0], bbz[4]-bbz[1], bbz[5]-bbz[2])/10000.
        hmax = hausd*1000
        if Cmpi.master and verbose > 1:
            print('generateOffsetIBM: remeshing surface mesh - maximum chordal deviation between final and initial \
                mesh:%g || maximum mesh step in final mesh:%g'%(hausd, hmax), flush=True)
        fixedConstraints = P.exteriorFaces(z)
        fixedConstraints = T.splitConnexity(fixedConstraints)
        z = G.mmgs(z, hausd=hausd, hmax=hmax, fixedConstraints=fixedConstraints)
        baseLocal[2] = [z]
    return None

def generateOffsetList__(tb, snears, offsetValues=[], dim=3, opt=False, nboxes=0, tbExtSym=None, blankCellsAlgo='xray', verbose=0):
    import Geom.IBM as D_IBM
    debugCheck = False

    if offsetValues == []: return []

    minSnear = min([snearLocal[0] for snearLocal in snears])

    dir_sym = getSymmetryPlaneInfo(tb, dim=dim)
    baseSYM = Internal.getNodesFromName1(tb, "SYM")
    listShiftBase = []
    if baseSYM is not None:
        # Keep only the real closed tb
        # Remove SYM Base & Zones
        tb = Internal.rmNodesByNameAndType(tb, 'SYM', 'CGNSBase_t')
        for b in Internal.getBases(tb):
            node = Internal.getNodesFromNameAndType(b, '*_sym', 'Zone_t')
            if node: listShiftBase.append(b[0])
        tb = Internal.rmNodesByNameAndType(tb, '*_sym*', 'Zone_t')

    nbases = len(Internal.getBases(tb))
    if opt and dim == 3:
        _autoRemeshGeom__(tb, verbose=verbose)

        # tbExtSym: tb version 2 - it is tb with an small extrusion outward of the calc. domain to guarantee a correct offset for the near body offsets.
        # This is a (very) temporary fix & is intended to be replaced with a more suitable approach after extensive testing.
        # Current use: 3D symmetric cases & needed for the CRM case 1 of the HLPW5.
        if tbExtSym is not None: _autoRemeshGeom__(tbExtSym, verbose=verbose)

    toffset = C.newPyTree()
    no_offsetGlobal = 0
    XRAYDIM1 = 450; XRAYDIM2 = 450
    for nob, baseLocal in enumerate(Internal.getBases(tb)):
        bname = baseLocal[0]

        # get bbox body
        BB = G.bbox(baseLocal)

        # CartRx: exterior domain
        offsetValMax = max(offsetValues[nob])
        alpha = 1.1
        delta = alpha*offsetValMax
        xmin = BB[0]-delta; ymin = BB[1]-delta; zmin = BB[2]-delta
        xmax = BB[3]+delta; ymax = BB[4]+delta; zmax = BB[5]+delta

        # CartRx: Cartesian core
        delta2 = max(BB[3]-BB[0], BB[4]-BB[1], BB[5]-BB[2])*0.02 # 2% seems enough for the external cases already tested
        xmin_core = BB[0]-delta2
        ymin_core = BB[1]-delta2
        zmin_core = BB[2]-delta2
        xmax_core = BB[3]+delta2
        ymax_core = BB[4]+delta2
        zmax_core = BB[5]+delta2

        if dim == 3: ni_core = 61; nj_core = 61; nk_core = 61
        else: ni_core = 101; nj_core = 101; nk_core = 101
        hi_core = (xmax_core-xmin_core)/(ni_core-1)
        hj_core = (ymax_core-ymin_core)/(nj_core-1)
        hk_core = (zmax_core-zmin_core)/(nk_core-1)
        h_core = min([4.*minSnear, hi_core, hj_core])
        if dim == 3: h_core = min(h_core, hk_core)
        else:
            zmin = 0; zmax = 0
            zmin_core = 0.; zmax_core = 0.
            hk_core = 0.

        # Do not extend the CartCore beyond the symmetry plane (symClose)
        if dir_sym > 0 and bname in listShiftBase:
            if   dir_sym == 1: xmin_core += delta2
            elif dir_sym == 2: ymin_core += delta2
            elif dir_sym == 3: zmin_core += delta2

        # CartRx: smaller and finer Cartesian core, bigger geometric factor
        XF0 = (xmin, ymin, zmin)
        XF1 = (xmax, ymax, zmax)
        XC0 = (xmin_core, ymin_core, zmin_core)
        XC1 = (xmax_core, ymax_core, zmax_core)
        H = (h_core, h_core, h_core)
        R = (1.3, 1.3, 1.3) # geometric factor
        b = G.cartRx3(XC0, XC1, H, XF0, XF1, R, dim=dim, rank=Cmpi.rank, size=Cmpi.size)

        if tbExtSym is not None: # get extended body next to sym plan (if any)
            tbLocal = Internal.getNodeFromNameAndType(tbExtSym, bname, 'CGNSBase_t')
            if tbLocal is None: tbLocal = baseLocal
        else:
            tbLocal = baseLocal

        C._initVars(tbLocal, 'cellN', 1.)
        C._initVars(b, 'cellN', 1.)

        # distance to wall
        t0 = time.perf_counter()
        DTW._distance2Walls(b, tbLocal, type='ortho', loc='nodes', signed=0)
        tElapse = time.perf_counter()-t0
        tElapse = Cmpi.allreduce(tElapse, op=Cmpi.MAX)
        if Cmpi.master and verbose > 0: print("generateOffsetIBM: generate list of offsets for base %d [DTW : %gs]"%(nob, tElapse), flush=True)

        # blanking (xray or tri)
        BM = numpy.ones((1, 1), dtype=numpy.int32)
        t = C.newPyTree(["BASE", Internal.getZones(b)])
        # using the input bodies provided (tb & tbox) - safe to use blankCellsTri
        if dim == 2 or blankCellsAlgo == 'xray': X._blankCells(t, [tbLocal], BM, blankingType='node_in', dim=dim, XRaydim1=XRAYDIM1, XRaydim2=XRAYDIM2)
        else: X._blankCellsTri(t, [tbLocal], BM, blankingType='node_in')
        C._initVars(t, '{TurbulentDistance} = {TurbulentDistance}*({cellN}>0.)-{TurbulentDistance}*({cellN}<1.)') # signed distance
        if debugCheck: Cmpi.convertPyTree2File(b, 'meshForOffsetBase%d.cgns'%nob)

        # generate offsets through isosurfaces
        preffixLocal = 'z_offsetBase'
        if nob >= nbases-nboxes: preffixLocal = 'Tbox_offsetBase'
        # all body offsets are prefaced by 'z_offsetBase' - only the zone name
        # all tbox offsets are prefaced by 'Tbox_offsetBase' - only the zone name
        for no_offset, offsetval in enumerate(offsetValues[nob]):
            if Cmpi.master and verbose > 1: print("generateOffsetIBM: Base %d - offset %d for value %g (snear %g)"%(nob, no_offset, offsetval, snears[nob][0]*2**no_offset), flush=True)
            iso = P.isoSurfMC(t, 'TurbulentDistance', offsetval)
            iso = Cmpi.allgatherZones(iso)
            iso = C.convertArray2Tetra(iso)
            iso = T.join(iso)
            if debugCheck and Cmpi.master:C.convertPyTree2File(iso, 'offset_Before%d_%d.cgns'%(nob, no_offset)) #leave here for now - related to cleanOffset
            _cleanOffset__(offset=iso, verbose=verbose)
            if debugCheck and Cmpi.master:C.convertPyTree2File(iso, 'offset_After%d_%d.cgns'%(nob, no_offset)) #leave here for now - related to cleanOffset
            iso = T.smooth(iso)
            iso[0] = '%s%d_%d'%(preffixLocal, nob, no_offset)
            D_IBM._setSnear(iso, snears[nob][0]*2**no_offset)
            C._addBase2PyTree(toffset, 'OFFSETBase%d_%d'%(nob, no_offset))
            toffset[2][no_offsetGlobal+1][2] = [iso]
            no_offsetGlobal += 1

    return toffset

def generateOffsetIBM(tbWithBox, nbases, nboxes, dfars, vmins, snears, dim=3, opt=False, tbExtSym=None, blankCellsAlgo='xray', tCartIn=False, verbose=0):
    """Automatic offset generation for AMR mesh."""
    
    # offsetvalues: determine how many offsets will finally be generated
    # avoids intersection of offset & BCs
    offsetValues = []
    for nob in range(nbases):
        dfarmaxLocal = dfars[nob]
        offsetPrev = 0.
        offsetValuesBase = []
        for level in range(len(vmins[nob])):
            hminLocal = snears[nob][0]
            offsetLocal = offsetPrev + hminLocal*(2**level) * vmins[nob][level]
            if offsetLocal < 0.99*dfarmaxLocal: # old: if offsetLocal < 0.99*dfarmax:
                offsetValuesBase.append(offsetLocal)
                offsetPrev = offsetLocal

        if not offsetValuesBase:
            if tCartIn:
                hminLocal = snears[nob][0]
                offsetLocal = hminLocal
                offsetValuesBase.append(offsetLocal)
            else:
                level = 0
                offsetLocal = offsetPrev + hminLocal*(2**level)*vmins[nob][level]
                raise ValueError('generateOffsetIBM: Base #%d has no offset values. The first offset (closest to the body) is at a \
                                distance of %g which is larger than the max allowable distance of %g. Exiting...'%(nob, offsetLocal, 0.99*dfarmaxLocal))
                Cmpi.abort(errorcode=1)

        offsetValues.append(offsetValuesBase)

    # generate list of offsets
    # tb & tbox
    if Cmpi.master: print("generateOffsetIBM: generate list of offsets", flush=True)
    toffset = generateOffsetList__(tbWithBox, snears, offsetValues=offsetValues, dim=dim, opt=opt, nboxes=nboxes, tbExtSym=tbExtSym, blankCellsAlgo=blankCellsAlgo, verbose=verbose)

    return toffset

#==================================================================
# Generate the coarse background grid for automatic AMR mesh generation
# Use the input background grid tIn if provided.
# Otherwise, generate an octree skeleton with mono-resolution.
#
# IN: 
#   tb (tree): geometry tree
#   tbWithBoxNoSym (tree): geometry tree with refinement zones and boxes - without symmetry zones
#   nbases (int): number of geometry bases and refinement zones
#   dfars (list of float): farfield distance from the bodies (per base)
#   vmins (list of list of int): vmin (number of cells per direction) per level per base
#   snears (list of list of float): snear (minimum cell spacing) per zone per base
#   snearsTb (list of list of float): snears for original geometry tree only
#   dim (2 or 3): problem dimension
#   levelMax (int): maximum number of refinement levels (0 = automatic)
#   octreeMode (0 or 1): octree generation mode (0: dfar is exact and snear varies, 1: the opposite)
#   numMinDxLarge (int): minimum number of cells at the largest Dx
#   tIn (tree, str or None): input background grid
#   fileNameSkeleton (str, optional): if provided, write the background skeleton mesh with file name fileNameSkeleton
# OUT: 
#   o (tree): coarse background mesh (NGON format)
#   dfars, vmins, snears: updated values
#   hmin (float): minimum spacing of the coarse mesh
#   tCartIn (boolean): True if tIn was used
#==================================================================
def _addPhysicalBCs__(o, dir_sym, dim=3):
    # Addition of Physical BCs on the skeleton NGON Mesh
    bbo = G.bbox(o)

    xmin = bbo[0]; ymin = bbo[1]; zmin = bbo[2]
    xmax = bbo[3]; ymax = bbo[4]; zmax = bbo[5]

    extFaces = P.exteriorFaces(o)
    extFaces = T.splitSharpEdges(extFaces, 80.)

    zbc_xmin = []; zbc_xmax = [];
    zbc_ymin = []; zbc_ymax = [];
    zbc_zmin = []; zbc_zmax = []
    for e in extFaces:
        bbe = G.bbox(e)
        xmine = bbe[0]; ymine = bbe[1]; zmine = bbe[2]
        xmaxe = bbe[3]; ymaxe = bbe[4]; zmaxe = bbe[5]
        dx = xmaxe-xmine; dy = ymaxe-ymine; dz = zmaxe-zmine
        if dx < __TOL__ and abs(xmine-xmin) < __TOL__: zbc_xmin.append(e)
        elif dx < __TOL__ and abs(xmaxe-xmax) < __TOL__: zbc_xmax.append(e)
        elif dy < __TOL__ and abs(ymine-ymin) < __TOL__: zbc_ymin.append(e)
        elif dy < __TOL__ and abs(ymaxe-ymax) < __TOL__: zbc_ymax.append(e)
        elif dz < __TOL__ and abs(zmine-zmin) < __TOL__: zbc_zmin.append(e)
        elif dz < __TOL__ and abs(zmaxe-zmax) < __TOL__: zbc_zmax.append(e)

    zbc_xmin = T.join(zbc_xmin); zbc_xmin[0] = 'xmin'
    zbc_xmax = T.join(zbc_xmax); zbc_xmax[0] = 'xmax'
    zbc_ymin = T.join(zbc_ymin); zbc_ymin[0] = 'ymin'
    zbc_ymax = T.join(zbc_ymax); zbc_ymax[0] = 'ymax'
    zbc_zmin = T.join(zbc_zmin); zbc_zmin[0] = 'zmin'
    zbc_zmax = T.join(zbc_zmax); zbc_zmax[0] = 'zmax'
    if dir_sym == 1:
        zbc_xmin[0] = C.getZoneName("BCSymmetryPlane")
        C._addBC2Zone(o, 'BCSymmetryPlane', "BCSymmetryPlane", subzone=zbc_xmin)
        C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_xmax)
    else:
        zbc_xmin[0] = C.getZoneName("BCFarfield")
        C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_xmin)
        C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_xmax)

    if dir_sym == 2:
        zbc_ymin[0] = C.getZoneName("BCSymmetryPlane")
        C._addBC2Zone(o, 'BCSymmetryPlane', "BCSymmetryPlane", subzone=zbc_ymin)
        C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_ymax)
    else:
        zbc_ymin[0] = C.getZoneName("BCFarfield")
        C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_ymin)
        C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_ymax)

    if dim == 2:
        zbc_zmin[0] = C.getZoneName("BCSymmetryPlane")
        zbc_zmax[0] = C.getZoneName("BCSymmetryPlane")
        C._addBC2Zone(o, 'BCSymmetryPlane', "BCSymmetryPlane", subzone=zbc_zmin)
        C._addBC2Zone(o, 'BCSymmetryPlane', "BCSymmetryPlane", subzone=zbc_zmax)
    else:
        if dir_sym == 3:
            zbc_zmin[0] = C.getZoneName("BCSymmetryPlane")
            C._addBC2Zone(o, 'BCSymmetryPlane', "BCSymmetryPlane", subzone=zbc_zmin)
            C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_zmax)
        else:
            zbc_zmin[0] = C.getZoneName("BCFarfield")
            C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_zmin)
            C._addBC2Zone(o, 'BCFarfield', "BCFarfield", subzone=zbc_zmax)

    return None

def updateSnears__(o, nbases, snears, dim=3, levelMax=0):
    snearsOut = copy.deepcopy(snears)
    snearMin = min(item for sub in snearsOut for item in sub)
    hmin_skel = (C.getMinValue(o, "centers:vol"))**(1/dim)
    hmin = hmin_skel * 2 ** (-levelMax)
    if Cmpi.master: print("generateIBMCoarseMesh: minimum grid spacing = %1.2e"%hmin, flush=True)
    if abs(hmin-snearMin) > __TOL__:
        for nob in range(nbases):
            # we only check the first zone of each base as CODA (currently)
            # cannot handle snear changes in the same base - no change in res at the surface of the IB (immersed boundary)
            snearMult = snearsOut[nob][0] // snearMin
            snearsOut[nob] = [snearMult*hmin]
    return snearsOut, hmin

def updateDfars__(o, tbWithBoxNoSym, dir_sym, dim=3, tCartIn=False, extrude=False, numMinDxLarge=1):
    dfars = []
    hmin_skel = (C.getMinValue(o,"centers:vol"))**(1/dim)
    bbo = G.bbox(o)
    minval_bbo = C.getMinValue(o, 'GridCoordinates')
    maxval_bbo = C.getMaxValue(o, 'GridCoordinates')

    for b in Internal.getBases(tbWithBoxNoSym):
        bbloc = G.bbox(b)
        minval_bbloc = C.getMinValue(b, 'GridCoordinates')
        maxval_bbloc = C.getMaxValue(b, 'GridCoordinates')

        dfarmax = 1e10
        for i in range(dim):
            isSkipMin, isSkipMax = False, False
            if tCartIn:
                if (minval_bbloc[i] <= minval_bbo[i] - 2*__TOL__): isSkipMin=True
                if (maxval_bbloc[i] >= maxval_bbo[i] + 2*__TOL__): isSkipMax=True
            if extrude and i == 1: continue
            if i+1 == dir_sym or isSkipMin: dfarmaxLocal = abs(bbloc[i+3]-bbo[i+3])
            elif isSkipMax: dfarmaxLocal = abs(bbloc[i]-bbo[i])
            else: dfarmaxLocal = min(abs(bbloc[i]-bbo[i]), abs(bbloc[i+3]-bbo[i+3]))
            dfarmax = min(dfarmaxLocal, dfarmax)
        dfars.append(dfarmax-(numMinDxLarge+1)*hmin_skel) # add one to numMinDxLarge as the check on the nodes, not the cells.

    return dfars

def generateSkeletonMesh__(tb, dfars, snears, dim=3, levelSkel=0, octreeMode=0):
    surfaces=[]; dfarList=[]; snearsList=[]; levelSkelList=[]
    # This clips the upper limit on the number of offset level to the input value.
    # This is needed to bypass G.adaptOctree that can be very expensive when we need a fine background (outside the offset levels) grid.
    forceUpperLimitOffset = True
    if levelSkel < 1:
        levelSkel = 50 # max value
        forceUpperLimitOffset = False

    # list of lists of dfars
    bodies = Internal.getBases(tb)
    if not isinstance(dfars, list):
        dfars = []
        for base in Internal.getBases(tb):
            dfarsTmp = []
            for z in Internal.getZones(base):
                n = Internal.getNodeFromName2(z, 'dfar')
                if n is not None: dfarsTmp.append(Internal.getValue(n)*1.)
            dfars.append(dfarsTmp)
    else:
        if len(bodies) != len(dfars):
            raise ValueError('generateIBMCoarseMesh: number of bodies is not equal to the size of dfars.')
        else:
            for nob, base in enumerate(Internal.getBases(tb)):
                bodies = Internal.getZones(base)
                if len(bodies) != len(dfars[nob]):
                    raise ValueError('generateIBMCoarseMesh: number of bodies is not equal to the size of dfars.')

    levelSkelInput = levelSkel
    for nob, base in enumerate(Internal.getBases(tb)):
        if min(dfars[nob]) > -1: #body snear is only considered if dfar_loc > -1
            # Check if base has '*_sym' zones. These zones are generated during the
            # symmetrization of the tb needed for symmetric cases
            numZones = len(Internal.getZones(base))
            numSnears = len(snears[nob])
            snearLocTmp = snears[nob]
            # snear does not include the symmetrized zones. If tb has these '*_sym' zones
            # snearLocTmp is equal to the double length of snear for that base
            if numZones > numSnears: snearLocTmp = snears[nob]+snears[nob]

            for noz, z in enumerate(Internal.getZones(base)):
                levelSkel = levelSkelInput
                surfaces.append(z)
                levelSkelLoc = int(math.log2(dfars[nob][noz]/snearLocTmp[noz])) # as the dfar is fixed we do not need a fraction of the dfar to get the levelSkelLoc
                if forceUpperLimitOffset: levelSkel = min(levelSkel, levelSkelLoc)
                dfarloc = dfars[nob][noz]
                snearloc = 2**levelSkel*snearLocTmp[noz]
                while snearloc > dfarloc/2: # security so that levelSkel is not too big
                    snearloc /= 2.
                    levelSkel -= 1
                levelSkelList.append(levelSkel)
                snearsList.append(snearloc)
                dfarList.append(dfarloc)

    o = G.octree(surfaces, snearList=snearsList, dfarList=dfarList, balancing=1, octreeMode=octreeMode)
    levelSkel = max(levelSkelList)

    # SYMMETRY - select only cells from one side
    # determine where the symmetry plane is
    dir_sym = getSymmetryPlaneInfo(tb, dim=dim)
    [xmin, ymin, zmin, xmax, ymax, zmax] = G.bbox(o)
    if dir_sym == 1:
        coordsym = 'CoordinateX'
        valsym = 0.5*(xmin+xmax)
    elif dir_sym == 2:
        coordsym = 'CoordinateY'
        valsym = 0.5*(ymin+ymax)
    elif dir_sym == 3:
        coordsym = 'CoordinateZ'
        valsym = 0.5*(zmin+zmax)
    if dir_sym > 0: o = P.selectCells(o,'{%s}>%g'%(coordsym, valsym-__TOL__), strict=1)

    if forceUpperLimitOffset:
        box = G.bbox(o)
        dxdydz_local = min(snearsList)
        nCellsCartesian_x = int((box[3]-box[0])/dxdydz_local)
        nCellsCartesian_y = int((box[4]-box[1])/dxdydz_local)
        nCellsCartesian_z = 0
        dz_local = box[5]-box[2]
        if dim == 3:
            nCellsCartesian_z = int((box[5]-box[2])/dxdydz_local)
            dz_local = dxdydz_local
        o = G.cart((box[0],box[1],box[2]), (dxdydz_local, dxdydz_local, dz_local), (nCellsCartesian_x+1, nCellsCartesian_y+1, nCellsCartesian_z+1))
    else:
        # adapt the mesh to get a single refinement level - uniform grid
        refined = True
        G._getVolumeMap(o)
        volminAll = C.getMinValue(o, "centers:vol")
        tol_vol = 1e-2*volminAll
        while refined:
            C._initVars(o, '{centers:indicator}=({centers:vol}>%g)'%(volminAll+tol_vol))
            if C.getMaxValue(o, "centers:indicator") > 1.-__TOL__:
                o = G.adaptOctree(o, 'centers:indicator', balancing=1)
                G._getVolumeMap(o)
            else:
                refined = False
        C._rmVars(o, ['centers:indicator', 'centers:vol'])

    while C.getNCells(o) < Cmpi.size:
        # when the background grid has less # of cells than the Cmpi.size the load and split during the adaptMesh
        # yields procs with 0 cells. This is a safeguard to avoid this.
        if Cmpi.master:
            print("generateIBMCoarseMesh: WARNING - Background Mesh Modification !", flush=True)
            print("generateIBMCoarseMesh: The background has been divided due to Nmpi (%d) > Ncells (%s)"%(Cmpi.size, C.getNCells(o)), flush=True)

        G._getVolumeMap(o)
        volminAll = C.getMinValue(o, "centers:vol")/2.
        tol_vol = 1e-2*volminAll
        C._initVars(o, '{centers:indicator}=({centers:vol}>%g)'%(volminAll+tol_vol))
        o = G.adaptOctree(o, 'centers:indicator', balancing=1)
        levelSkel -= 1

    if dim == 2: T._addkplane(o)
    o = C.convertArray2NGon(o)
    _addPhysicalBCs__(o, dir_sym, dim=dim)
    Internal._adaptNGon32NGon4(o)
    return o, levelSkel

def generateIBMCoarseMesh(tb, tbWithBoxNoSym, nbases, dfars, vmins, snears, snearsTb, dim=3, levelMax=0, octreeMode=0, numMinDxLarge=1, tIn=None, fileNameSkeleton=None):
    """Generate the coarse background grid for automatic AMR mesh generation."""
    
    # use tIn (background grid) or automatically generate octree skeleton
    tCartIn = False
    extrude = False

    if tIn is None:
        if Cmpi.master: print('generateIBMCoarseMesh: automatic background grid generation', flush=True)
        # levelSkel: initial refinement level of the skeleton octree
        o, newLevelMax = generateSkeletonMesh__(tb, dfars, snearsTb, dim=dim, levelSkel=levelMax, octreeMode=octreeMode)

        # correct vmins to match newLevelMax if necessary
        if newLevelMax != levelMax:
            if Cmpi.master and levelMax > 1:
                print('generateIBMCoarseMesh: input number of AMR levels too high - using automatic number of refinement levels instead', flush=True)
                print('generateIBMCoarseMesh: AMR levels: old levelMax = %d | new levelMax = %d'%(levelMax, newLevelMax), flush=True)
            levelMax = newLevelMax
            for nob in range(nbases):
                while len(vmins[nob]) < newLevelMax: vmins[nob].append(vmins[nob][-1]) # if newLevelMax > levelMax
                vmins[nob] = vmins[nob][:newLevelMax] # if newLevelMax < levelMax
    else:
        if Cmpi.master: print("generateIBMCoarseMesh: using input background grid", flush=True)
        tCartIn = True
        if isinstance(tIn, str): o = Cmpi.convertFile2PyTree(tIn)
        else: o = Internal.copyTree(tIn)
        deltaY = (C.getMinValue(o, 'centers:vol'))**(1/dim)
        ymin, ymax = C.getMinValue(o, 'CoordinateY'), C.getMaxValue(o, 'CoordinateY')
        if abs((ymax-ymin)-deltaY) < 1.e-08: extrude = True
        if Cmpi.master and extrude: print("generateIBMCoarseMesh: 2.5D test case - extrusion in the Y-direction", flush=True)

    #============================
    # STEP 2.2: Update snears
    #============================
    # Modifies the snears such that they are always a multiple of the smallest snear
    # Needed to guarantee a smooth transition of the flow field
    # If octree=0, this guarantees that the min snear previous obtained is propagated to the other snears
    o = G.getVolumeMap(o)
    snears, hmin = updateSnears__(o, nbases, snears, dim=dim, levelMax=levelMax)

    #============================
    # STEP 2.3: Update dfars
    #============================
    # New calc. of dfar max. This is done based on the distance between the IBM & the domain edges.
    # The min of this becomes the dfar max. Need to consider the tbox also as cannot have hanging nodes @ BC
    # is per base so there are no cross-contamination constraints (e.g. tbox containing tb)
    dir_sym = getSymmetryPlaneInfo(tb, dim=dim)
    dfars = updateDfars__(o, tbWithBoxNoSym, dir_sym, dim=dim, tCartIn=tCartIn, extrude=extrude, numMinDxLarge=numMinDxLarge)

    # mandatory save file for loadAndSplit for adaptation
    if Cmpi.master and fileNameSkeleton is not None: C.convertPyTree2File(o, fileNameSkeleton)
    Cmpi.barrier()

    return o, dfars, vmins, snears, hmin, tCartIn

#==================================================================
# Check and prepare the input parameters of generateAMRMesh
# Handles the symmetry base, base names, snears/vmins, tbox and the variable-snear zones.
#
# IN: 
#   tb (tree): geometry tree (IBM bodies)
#   tbox (tree or None): refinement boxes
#   tbExtSym (str or None): expert/debug symmetry extension file
#   vmins (int or list): vmin (number of cells per direction) per level per base
#   vminsTbox (int or list): vmins for refinement boxes
#   snears (float or list): snear (minimum cell spacing) per zone per base
#   levelMax (int): maximum number of refinement levels (0 = automatic)
#   dim (2 or 3): problem dimension
#   verbose (int): verbosity level (0: no print, 1: print intermediate step info, 2: print debug info)
# OUT: 
#   tbNoSym, tbWithBox, tbWithBoxNoSym, tbExtSym (trees)
#   nbases, nboxes (int)
#   snears, snearsTb, vmins (lists)
#==================================================================
def checkVmins__(tb, vmins, levelMax):
    if levelMax < 1: levelMax = 50 # max value

    nbases = len(Internal.getBases(tb))

    if isinstance(vmins,list):
        if not vmins:
            raise ValueError('getIBMInfo: vmins list is empty. Exiting...')
            Cmpi.abort(1)

        vminList = copy.deepcopy(vmins)
        if not isinstance(vminList[0], list):
            # flat list -> one list, replicated to all bases
            vminList = [vminList]
    else:
        # scalar -> one list, replicated to all bases
        vminList = [[vmins]]

    if len(vminList) > nbases: vminList = vminList[:nbases]
    while len(vminList) < nbases: vminList.append(vminList[-1])

    vminsOut = []
    for nob in range(nbases):
        vb = vminList[nob]
        if not isinstance(vb, list): vb = [vb]
        vb = (vb + [vb[-1]]*levelMax)[:levelMax] # pad by repeating the last value, then truncate to levelMax
        vb = [max(5,v) for v in vb] # vmin values should not be inferior to a given threshold (5)
        vminsOut.append(vb)

    return vminsOut

def checkSnears__(tb, snears):
    if not isinstance(snears, list):
        snearList = []
        for b in Internal.getBases(tb):
            bodies = Internal.getZones(b)
            snearLocal = [snears*1.]*len(bodies)
            for c, z in enumerate(bodies):
                n = Internal.getNodeFromName2(z, 'snear')
                if n is not None: snearLocal[c] = Internal.getValue(n)*1.
            snearList.append(snearLocal)
        snearsOut = snearList
    else:
        snearsOut = copy.deepcopy(snears)
        bodies = Internal.getZones(tb)
        if len(bodies) != len(snearsOut):
            raise ValueError('getIBMInfo: number of bodies is not equal to the size of snears. Exiting...')
            Cmpi.abort(errorcode=1)

    return snearsOut

def checkBases__(tbNoSym, tbox):
    # check consistency of base names in tb and tbox
    # check that tb does not have base names that repeat
    # check that the tb and tbox do not have the same names
    baseNameListLocal = []
    nbases = 0
    nboxes = 0
    for b in Internal.getBases(tbNoSym):
        if b[0] in baseNameListLocal:
            raise ValueError('getIBMInfo: geom tree (tb) must have bases with distinct names. Exiting...')
            Cmpi.abort(errorcode=1)
        else:
            nbases += 1
            baseNameListLocal.append(b[0])
    if tbox is not None:
        for b in Internal.getBases(tbox):
            if b[0] in baseNameListLocal:
                raise ValueError('getIBMInfo: geom and refinement trees (tb & tbox) share at least one base name. \
                    Tbox must have base names that are distinct to those found in tb. Exiting...')
                Cmpi.abort(errorcode=1)
            else:
                nboxes += 1
                baseNameListLocal.append(b[0])
    return nbases+nboxes, nboxes

def checkSymmetryBase__(tb, tbExtSym):
    # Check if tb has a symmetry plane
    baseSYM = Internal.getNodesFromName1(tb, 'SYM')
    tbNoSym = Internal.copyTree(tb)

    if baseSYM:
        # Remove SYM Base & Zones - keep real closed tb & tbox
        tbNoSym = Internal.rmNodesByNameAndType(tb, 'SYM', 'CGNSBase_t')
        tbNoSym = Internal.rmNodesByNameAndType(tbNoSym, '*_sym*', 'Zone_t')

        if tbExtSym is not None:
            # Keep this option for expert & debug purposes
            tbExtSym = C.convertFile2PyTree(tbExtSym)
        else:
            # Default operating mode
            tbExtSym = createExtension(tbNoSym)
            if len(Internal.getZones(tbExtSym)) == len(Internal.getZones(tbNoSym)): tbExtSym = None

    return tbNoSym, tbExtSym

def checkRefinementBoxes__(tb, tbNoSym, tbox, vmins, snears, vminsTbox, levelMax=0):
    # create tb & tbNoSym that include the tbox
    # update vmins and snears
    vminsOut = copy.deepcopy(vmins)
    snearsOut = copy.deepcopy(snears)
    tbWithBox = Internal.copyTree(tb)
    tbWithBoxNoSym = Internal.copyTree(tbNoSym)

    if tbox:
        snearsTbox = checkSnears__(tbox, 1)
        vminsTbox = checkVmins__(tbox, vminsTbox, levelMax)

        tbWithBox[2] += Internal.getBases(tbox)
        tbWithBoxNoSym[2] += Internal.getBases(tbox)

        vminsOut.extend(vminsTbox)
        snearsOut.extend(snearsTbox)

    return tbWithBox, tbWithBoxNoSym, vminsOut, snearsOut

def checkRefinementZones__(tbNoSym, tbWithBox, tbWithBoxNoSym, nbases, nboxes, vmins, snears, dim=3, levelMax=0):
    # modify tbWithBox & tbWithBoxNoSym for the variable snear locations
    # modify the vmins, snears, nbases, & nboxes
    vminsOut = copy.deepcopy(vmins)
    snearsOut = copy.deepcopy(snears)
    tbWithBoxOut = Internal.copyRef(tbWithBox)
    tbWithBoxNoSymOut = Internal.copyRef(tbWithBoxNoSym)

    snearsOut, tboxSnear, snearsTboxSnear, vminsTboxSnear = getRefinementZones__(tbNoSym, vminsOut, snearsOut, dim=dim)
    if tboxSnear:
        nboxesSnear = len(Internal.getBases(tboxSnear))
        vminsTboxSnear = checkVmins__(tboxSnear, vminsTboxSnear, levelMax)

        tbWithBoxOut[2] = tbWithBoxOut[2] + Internal.getBases(tboxSnear)
        tbWithBoxNoSymOut[2] = tbWithBoxNoSymOut[2] + Internal.getBases(tboxSnear)

        vminsOut.extend(vminsTboxSnear)
        snearsOut.extend(snearsTboxSnear)

        nbases += nboxesSnear
        nboxes += nboxesSnear

    return tbWithBoxOut, tbWithBoxNoSymOut, vminsOut, snearsOut, nbases, nboxes

def getRefinementZones__(tb, vmins, snears, dim=3):
    import Geom.PyTree as D
    import Geom.IBM as D_IBM

    tboxSnear = []
    snearsTboxSnear = []
    vminsTboxSnear = []

    # per base - snear in zones are all equal?
    for nob, baseLocal in enumerate(Internal.getBases(tb)):
        snearsLocal = snears[nob]
        vminsLocal = vmins[nob]
        snearsLocal = list(set(snearsLocal))
        maxSnearLocal = max(snearsLocal)

        if len(snearsLocal) > 1: # different snear values in base
            # update snears based in maxSnearLocal
            snears[nob] = [maxSnearLocal]*len(snears[nob])

            # find zones with local snear < maxSnearLocal
            # Set vmin per zone - if not specifically set in tb the default 5 is used
            for z in Internal.getZones(baseLocal):
                vminLocal = Internal.getNodeFromName2(z, 'vmin')
                if vminLocal is not None:
                    vminLocal = Internal.getValue(vminLocal)
                    if isinstance(vminLocal, numpy.ndarray): vminLocal = vminLocal.tolist()
                    else: vminLocal = [vminLocal]
                    vminLocal.append(5)
                else:
                    vminLocal = [5]*len(vminsLocal)


                snearLocal = Internal.getNodeFromName2(z, 'snear')
                if snearLocal is not None: snearLocal = Internal.getValue(snearLocal)
                else: continue

                if snearLocal < maxSnearLocal*0.9:
                    zoneLocal = Internal.copyTree(z)
                    zoneLocal = Internal.rmNodesByName(zoneLocal, '.Solver#define')

                    # Close the open zone/base from tb
                    if dim == 2:
                        zoneLocal = D_IBM.closeContour(zoneLocal)
                        zoneLocal = T.reorder(zoneLocal, (1,2,3))
                        zoneLocal = D.uniformize(zoneLocal, N=1000)
                    else:
                        zoneLocal = D_IBM.closeSurface(zoneLocal, isSmooth=True)
                        zoneLocal = Internal.getZones(zoneLocal)
                        zoneLocal = Internal.rmNodesByName(zoneLocal, 'FlowSolution#Centers')
                        zoneLocal = T.join(zoneLocal)

                    # Add closed zone to tboxSnear
                    tboxSnear.extend(['Base%d_%s'%(nob, z[0]), zoneLocal])

                    # update snearsTboxSnear
                    snearsTboxSnear.append([snearLocal])

                    # update vminsTboxSnear
                    vminsTboxSnear.append(vminLocal)

    if tboxSnear:
        tboxSnear = C.newPyTree(tboxSnear)
    else:
        tboxSnear = None

    return snears, tboxSnear, snearsTboxSnear, vminsTboxSnear

def getIBMInfo(tb, tbox, tbExtSym, vmins, vminsTbox, snears, dim=3, levelMax=0, verbose=0):
    """Get IBM information for automatic AMR mesh generation."""

    #============================
    # STEP 1.1: Check symmetry base
    #============================
    tbNoSym, tbExtSym = checkSymmetryBase__(tb, tbExtSym)

    #============================
    # STEP 1.2: Check bases
    #============================
    nbases, nboxes = checkBases__(tbNoSym, tbox)

    #============================
    # STEP 1.3: Check snears
    #============================
    snears = checkSnears__(tbNoSym, snears)
    # Note: snearsTb is the snears of the tb (without symmetry planes/zones) with the same format as in tb
    # Needed for G.octree
    snearsTb = copy.deepcopy(snears)

    #============================
    # STEP 1.4: Check vmins
    #============================
    vmins = checkVmins__(tbNoSym, vmins, levelMax)

    if Cmpi.master and verbose > 1:
        print('getIBMInfo: Debug - after check snears/vmins - snears =', snears, flush=True)
        print('getIBMInfo: Debug - after check snears/vmins - vmins =', vmins, flush=True)
        print('getIBMInfo: Debug - after check snears/vmins - nbases =', nbases, flush=True)
        print('getIBMInfo: Debug - after check snears/vmins - nboxes =', nboxes, flush=True, end="\n\n")

    #============================
    # STEP 1.5: Check tbox
    #============================
    tbWithBox, tbWithBoxNoSym, vmins, snears = checkRefinementBoxes__(tb, tbNoSym, tbox, vmins, snears, vminsTbox, levelMax=levelMax)
    if Cmpi.master and verbose > 1:
        print('getIBMInfo: Debug - after check tbox - snears =', snears, flush=True)
        print('getIBMInfo: Debug - after check tbox - vmins =', vmins, flush=True, end="\n\n")

    #============================
    # STEP 1.6: Check multi. snears
    #============================
    # Behavior for vmins to variable snear zones
    # 1) snear zone has a specific vmin in #Solver.define--> use that vmin
    # 2) snear zone doesnt have a specific vmin in #Solver.define --> use the default vmin of 5
    tbWithBox, tbWithBoxNoSym, vmins, snears, nbases, nboxes = checkRefinementZones__(tbNoSym, tbWithBox, tbWithBoxNoSym,
                                                                                      nbases, nboxes, vmins, snears,
                                                                                      dim=dim, levelMax=levelMax)
    if Cmpi.master and verbose > 1:
        print('getIBMInfo: Debug - after check multi snears - snears =', snears, flush=True)
        print('getIBMInfo: Debug - after check multi snears - vmins =', vmins, flush=True)
        print('getIBMInfo: Debug - after check multi snears - nbases =', nbases, flush=True)
        print('getIBMInfo: Debug - after check multi snears - nboxes =', nboxes, flush=True, end="\n\n")

    return tbNoSym, tbWithBox, tbWithBoxNoSym, tbExtSym, nbases, nboxes, vmins, snears, snearsTb

#==================================================================
# Automatic AMR mesh adaptation.
# Adapt the skeleton mesh with the XCore AdaptMesh algorithm (by I. Hammani).
# Refinement wrt the bodies (finest level) and the offset surfaces.
#
# IN: 
#   fileNameSkeleton (str): file name of the skeleton mesh (NGON, from generateIBMCoarseMesh)
#   hmin (float): minimum spacing of the coarse mesh
#   tb (tree): geometry tree used for blanking/tagging
#   toffset (tree): offset surfaces (from generateOffsetIBM)
#   dim (2 or 3): problem dimension
#   loadBalancing (boolean): if True, load-balance operation after each adaptation
#   opt (boolean): if True, shift the offset closest to the body
#   nboxes (int): number of refinement zones and boxes
#   blankCellsAlgo (str): blanking algorithm ('xray' or 'tri')
#   elementType (str): output mesh element type ('HEXA' or 'NGON')
# OUT: 
#   t (tree): adapted AMR mesh with one zone per processor
#==================================================================
def holeInterpolatedWrapper__(to, opt, noffsets, cellNNameLocal='cellN', dirLocal=0, functionName='Tagging'):
    # artificial shift the location of the boundary by depthLocal cells inwards (inside the body)
    # needed for the offset closest to the body as opt=True might coarsen certain critical regions (observed with CRM case 1 of the HLPW5)
    depthLocal = -1 # This should be number of cells. -> x2 to go from nodes to cells
    if opt:
        if noffsets == 0:   depthLocal = -3
        elif noffsets == 1: depthLocal = -2
    depthLocalFactor=1
    depthLocal=depthLocal*depthLocalFactor
    if depthLocal<-2 and depthLocalFactor>1:
        for i in range(int(abs(depthLocal)/2)):
            if Cmpi.master: print('%s :: recursive X.setHoleInterpolatedPoints: %d/%d'%(functionName,i,int(abs(depthLocal)/2)),flush=True)
            C._initVars(to, '{%s}={%s}>0.'%(cellNNameLocal,cellNNameLocal))
            to = X.setHoleInterpolatedPoints(to, depth=-2, cellNName=cellNNameLocal, loc='nodes')#, dir=dirLocal)
    else:
        if Cmpi.master: print('%s :: single X.setHoleInterpolatedPoints: %d'%(functionName,depthLocal),flush=True)
        to = X.setHoleInterpolatedPoints(to, depth=depthLocal, cellNName=cellNNameLocal, loc='nodes')#, dir=dirLocal)
    #if Cmpi.master: print('%s :: single X.setHoleInterpolatedPoints: %d'%(functionName,depthLocal),flush=True)
    #to = X.setHoleInterpolatedPoints(to, depth=depthLocal, cellNName=cellNNameLocal, loc='nodes', dir=dirLocal)
    return to

def tagOutsideBody__(o, body, dim=3, h_target=-1., opt=False, noffsets=None, coarseXray=False, blankCellsAlgo='xray'):
    # To avoid adapting inside the bodies when the bodies and the tbox intersect we have this function.
    # It tags the inside of the bodies as cellN=0 and then multiplies the indicator. i.e. the parts inside the body will be zero.

    to = C.newPyTree(["OCTREE"]); to[2][1][2]=Internal.getZones(o)
    C._initVars(to, 'centers:indicatorTmp', 0.)

    if dim == 2: body = T.addkplane(body)
    bodies1 = [Internal.getZones(body)]
    bb1 = G.bbox(body)
    L1 = max(bb1[3]-bb1[0], bb1[4]-bb1[1])
    if dim == 3: L1 = max(L1, bb1[5]-bb1[2])

    BM = numpy.ones((1,1), dtype=Internal.E_NpyInt)

    # ideally we should use blankCellsTri to avoid XRAYDIM but currently not safe
    XRAYDIM1 = int(L1/h_target) + 10;
    # [Temp. Patch] - This need to be generalized. Works for all test cases currently considered but the sample size is limited to 2 in 3D (M6 & CRM Case1 HLPW5)
    if (noffsets is None) or (noffsets > 2) or coarseXray: XRAYDIM1 = max(500, min(5000, XRAYDIM1)) #x1
    elif noffsets == 2: XRAYDIM1 = max(1500, min(15000, XRAYDIM1)) #x3
    elif noffsets == 1: XRAYDIM1 = max(2500, min(25000, XRAYDIM1)) #x5
    elif noffsets == 0: XRAYDIM1 = max(5000, min(50000, XRAYDIM1)) #x10
    # XRAYDIM1 = max(500, min(5000, XRAYDIM1)); # XRAYDIM1 = max(5000, min(50000, XRAYDIM1)); is too expensive need to find another solution
    C._initVars(to, "cellNIn", 1.)

    # body - offset body - blankCells is more tested due to uncertainties on the quality of the offset
    if dim == 2: to = X.blankCells(to, bodies1, BM, blankingType='node_in',
                                   XRaydim1=XRAYDIM1, XRaydim2=XRAYDIM1, dim=dim,
                                   cellNName='cellN') # or blankCellsAlgo == 'xray'
    else: to = X.blankCellsTri(to, bodies1, BM, blankingType='node_in', cellNName='cellN')

    to = holeInterpolatedWrapper__(to, opt, noffsets, cellNNameLocal='cellN', dirLocal=int(dim), functionName='tagOutsideBody')
    to = C.node2Center(to,["cellN"])
    C._initVars(to, "{centers:indicatorTmp} = ({centers:cellN}>0)")
    C._rmVars(to, ["cellN","centers:cellN"])
    o = Internal.getZones(to)[0]
    return o

def tagInsideOffset__(o, offset1=None, offset2=None, dim=3, h_target=-1., opt=False, noffsets=None, coarseXray=False, blankCellsAlgo='xray'):
    to = C.newPyTree(["OCTREE"]); to[2][1][2] = Internal.getZones(o)
    C._initVars(to, 'centers:indicatorTmp', 0.)

    isTbox = False
    if offset1 is None:
        offset1 = Internal.copyTree(offset2)
        isTbox = True

    if dim == 2:
        offset1 = T.addkplane(offset1)
        offset2 = T.addkplane(offset2)
    bodies1 = [Internal.getZones(offset1)] # tag for refinement outside of offset1 (cgns base of tb or tbox)
    bodies2 = [Internal.getZones(offset2)] # tag for refinement inside of offset2

    # bodies1 - tb & tbox - blankCellsTri is safe due to assure quality of the input
    # bodies2 - offset body - blankCells is more tested due to uncertainties on the quality of the offset

    BM = numpy.ones((1,1), dtype=Internal.E_NpyInt)

    bb1 = G.bbox(offset1)
    bb2 = G.bbox(offset2)
    L1 = max(bb1[3]-bb1[0], bb1[4]-bb1[1])
    L2 = max(bb2[3]-bb2[0], bb2[4]-bb2[1])
    if dim == 3:
        L1 = max(L1, bb1[5]-bb1[2])
        L2 = max(L1, bb2[5]-bb2[2])

    # ideally we should use blankCellsTri to avoid XRAYDIM but currently not safe
    XRAYDIM1 = int(L1/h_target) + 10; XRAYDIM2 = int(L2/h_target) + 10
    # [Temp. Patch] - This need to be generalized. Works for all test cases currently considered but the sample size is limited to 2 in 3D (M6 & CRM Case1 HLPW5)
    # XRAYDIM1 = min(5000, XRAYDIM1); XRAYDIM2 = min(5000, XRAYDIM2)
    # XRAYDIM1 = max(500, XRAYDIM1); XRAYDIM2 = max(500, XRAYDIM2)
    if (noffsets is None) or (noffsets > 2) or coarseXray:
        XRAYDIM1 = max(500, min(5000, XRAYDIM1)) #x1
        XRAYDIM2 = max(500, min(5000, XRAYDIM2)) #x1
    elif noffsets == 2:
        XRAYDIM1 = max(1500, min(15000, XRAYDIM1)) #x3
        XRAYDIM2 = max(1500, min(15000, XRAYDIM2)) #x3
    elif noffsets == 1:
        XRAYDIM1 = max(2500, min(25000, XRAYDIM1)) #x5
        XRAYDIM2 = max(2500, min(25000, XRAYDIM2)) #x5
    elif noffsets == 0:
        XRAYDIM1 = max(5000, min(50000, XRAYDIM1)) #x10
        XRAYDIM2 = max(5000, min(50000, XRAYDIM2)) #x10

    C._initVars(to, "cellNOut", 1.)
    C._initVars(to, "cellNIn", 1.)

    if dim == 2 or blankCellsAlgo == 'xray': to = X.blankCells(to, bodies2, BM, blankingType='node_in',
                                                               XRaydim1=XRAYDIM2, XRaydim2=XRAYDIM2, dim=dim,
                                                               cellNName='cellNIn')
    else: to = X.blankCellsTri(to, bodies2, BM, blankingType='node_in', cellNName='cellNIn')

    if isTbox: C._initVars(to, '{cellN}=({cellNIn} < 1)')
    else:
        if dim == 2 : to = X.blankCells(to, bodies1, BM, blankingType='node_in',
                                        XRaydim1=XRAYDIM1, XRaydim2=XRAYDIM1, dim=dim,
                                        cellNName='cellNOut') #or blankCellsAlgo == 'xray'
        else: to = X.blankCellsTri(to, bodies1, BM, blankingType='node_in', cellNName='cellNOut')
        to = holeInterpolatedWrapper__(to, opt, noffsets, cellNNameLocal='cellNOut', functionName='tagInsideOffset', dirLocal=int(dim))
        C._initVars(to, '{cellN} = ({cellNIn} < 1)*({cellNOut} > 0.)')

    to = C.node2Center(to, ["cellN"])
    C._initVars(to, "{centers:indicatorTmp} = ({centers:cellN} > 0.)")

    G._getVolumeMap(to)
    vol_target = (h_target**dim) * 1.01 # add a tolerance
    C._initVars(to, "{centers:indicatorTmp}={centers:indicatorTmp}*({centers:vol}>%g)"%(vol_target))

    C._rmVars(to, ["cellN", "cellNIn", "cellNOut", "centers:cellN", "centers:vol", "centers:h"])
    o = Internal.getZones(to)[0]
    return o

def createQuadSurfaceFromNgonPointListBigFace__(a, cranges, indices_owners=[], dimPb=3):
    a = Internal.getZones(a)[0] # get first zone
    # Recuperation des donnees de connectivite
    faces = Internal.getNGonNode(a)
    vol_cells = Internal.getNFaceNode(a)

    EC_faces = Internal.getNodeFromName(faces, "ElementConnectivity")[1]
    EC_volcells = Internal.getNodeFromName(vol_cells, "ElementConnectivity")[1]
    offset_faces = Internal.getNodeFromName(faces, "ElementStartOffset")[1]
    offset_volcells = Internal.getNodeFromName(vol_cells, "ElementStartOffset")[1]
    length_faces = offset_faces[1:] - offset_faces[:-1]

    coords_x = Internal.getNodeFromName(a, "CoordinateX")[1]
    coords_y = Internal.getNodeFromName(a, "CoordinateY")[1]
    coords_z = Internal.getNodeFromName(a, "CoordinateZ")[1]
    nb_vertices = len(coords_x)

    # Initialisation
    if indices_owners is None:
        indices_owners = range(len(offset_volcells) - 1)
    n_smallfaces = 4 if dimPb == 3 else 2

    big_faces = []
    # Traitement des volumes
    for idx_vol in indices_owners:
        stride = cranges[idx_vol]
        stride_offset = numpy.cumsum(stride)
        start = offset_volcells[idx_vol]

        # Faces candidates à fusionner
        for side, count in enumerate(stride):
            if count == n_smallfaces:
                start_idx = stride_offset[side - 1] if side > 0 else 0
                indices_faces = EC_volcells[start + start_idx : start + stride_offset[side]]

                conn_Nfaces = numpy.zeros((n_smallfaces, 4), dtype=Internal.E_NpyInt)

                indices_faces = numpy.array(indices_faces)
                face_lengths = length_faces[indices_faces - 1]
                quad_mask = face_lengths == 4
                non_quad_mask = ~quad_mask

                quad_indices = indices_faces[quad_mask]
                non_quad_indices = indices_faces[non_quad_mask]

                # On récupère directement les 4 nœuds pour chaque face
                n_quad_indices = len(quad_indices)
                n_non_quad_indices = len(non_quad_indices)

                # Création du tableau pour stocker les connectivités quad
                conn_Nfaces_quad = numpy.zeros((n_quad_indices, 4), dtype=Internal.E_NpyInt)
                conn_Nfaces_non_quad = numpy.zeros((n_non_quad_indices, 4), dtype=Internal.E_NpyInt)

                # quad faces
                f_start = offset_faces[quad_indices - 1]
                for i in range(4):
                    conn_Nfaces_quad[:, i] = EC_faces[f_start + i]

                # non quad faces
                i=0
                for face_idx in non_quad_indices:
                    f_start = offset_faces[face_idx - 1]
                    f_len = length_faces[face_idx - 1]
                    face_nodes = EC_faces[f_start : f_start + f_len]

                    xyz = numpy.vstack((coords_x[face_nodes - 1], coords_y[face_nodes - 1], coords_z[face_nodes - 1]))
                    center = (xyz.max(axis=1) + xyz.min(axis=1)) / 2
                    dist = numpy.sqrt(numpy.sum((xyz - center[:, numpy.newaxis])**2, axis=0))
                    mask = dist >= 0.8 * dist.max()
                    filtered_nodes = face_nodes[mask]
                    conn_Nfaces_non_quad[i, :len(filtered_nodes)] = filtered_nodes
                    i+=1
                conn_Nfaces = numpy.concatenate((conn_Nfaces_quad, conn_Nfaces_non_quad))

                # Reconstitution du gros quadrangle
                reorder = reorderNodesInCanonicalOrderForBigFace3D__ if dimPb == 3 else reorderNodesInCanonicalOrderForBigFace2D__
                big_faces.append(reorder(conn_Nfaces))
    # Flatten et finalisation
    flattened_faces = numpy.array([pt for quad in big_faces for pt in quad], dtype=Internal.E_NpyInt)
    n_faces = len(big_faces)

    zone = Internal.newZone(name="Zone", zsize=[[nb_vertices, n_faces, 0]], ztype="Unstructured")
    gc = Internal.newGridCoordinates(parent=zone)
    Internal.newDataArray("CoordinateX", coords_x, parent=gc)
    Internal.newDataArray("CoordinateY", coords_y, parent=gc)
    Internal.newDataArray("CoordinateZ", coords_z, parent=gc)
    Internal.newElements("GridElements", etype=7, econnectivity=flattened_faces, erange=[1, n_faces], eboundary=0, parent=zone)
    return zone

def createQuadSurfaceFromNgonPointListSmallFace__(a, PL):
    a = Internal.getZones(a)[0] # get first zone
    faces = Internal.getNGonNode(a)
    #vol_cells = Internal.getNFaceNode(a)

    EC_faces = Internal.getNodeFromName(faces, "ElementConnectivity")[1]
    offset_faces = Internal.getNodeFromName(faces, "ElementStartOffset")[1]
    length_faces = offset_faces[1:] - offset_faces[:-1]

    coords_x = Internal.getNodeFromName(a, "CoordinateX")[1]
    coords_y = Internal.getNodeFromName(a, "CoordinateY")[1]
    coords_z = Internal.getNodeFromName(a, "CoordinateZ")[1]
    nb_vertices = len(coords_x)

    estimated_size = len(PL) * 4
    new_EC_faces = numpy.zeros(estimated_size, dtype=Internal.E_NpyInt)
    idx_new = 0

    for idx in PL:
        start = offset_faces[idx - 1]
        n_nodes = length_faces[idx - 1]
        face_nodes = EC_faces[start : start + n_nodes]

        if n_nodes == 4:
            new_EC_faces[idx_new : idx_new + 4] = face_nodes
            idx_new += 4
        else:
            nodes_idx = face_nodes - 1
            x, y, z = coords_x[nodes_idx], coords_y[nodes_idx], coords_z[nodes_idx]

            cx = (x.max() + x.min()) / 2
            cy = (y.max() + y.min()) / 2
            cz = (z.max() + z.min()) / 2
            dist = numpy.sqrt((x - cx)**2 + (y - cy)**2 + (z - cz)**2)
            mask = dist >= 0.8 * dist.max()

            kept = face_nodes[mask]
            count = len(kept)
            new_EC_faces[idx_new : idx_new + count] = kept
            idx_new += count

    new_EC_faces = new_EC_faces[:idx_new]

    # Création de la zone
    zone = Internal.newZone(name="Zone", zsize=[[nb_vertices, len(PL), 0]], ztype="Unstructured")
    gc = Internal.newGridCoordinates(parent=zone)
    Internal.newDataArray("CoordinateX", value=coords_x, parent=gc)
    Internal.newDataArray("CoordinateY", value=coords_y, parent=gc)
    Internal.newDataArray("CoordinateZ", value=coords_z, parent=gc)

    Internal.newElements(
        name="GridElements",
        etype=7,
        econnectivity=new_EC_faces,
        erange=[1, len(PL)],
        eboundary=0,
        parent=zone)

    return zone

def findFifthNode__(idx, offset_faces, length_faces, EC_faces, coordsx_a, coordsy_a, coordsz_a):
    idx_face_init = offset_faces[idx-1]
    len_face = length_faces[idx-1]
    EC_ngon_faces = EC_faces[idx_face_init:idx_face_init+len_face]
    x_5 = coordsx_a[EC_ngon_faces-1]
    y_5 = coordsy_a[EC_ngon_faces-1]
    z_5 = coordsz_a[EC_ngon_faces-1]

    x_center = (numpy.max(x_5)+numpy.min(x_5))/2
    y_center = (numpy.max(y_5)+numpy.min(y_5))/2
    z_center = (numpy.max(z_5)+numpy.min(z_5))/2

    dists_from_center = ((x_5-x_center)**2+(y_5-y_center)**2+(z_5-z_center)**2)**0.5
    max_dist = numpy.max(dists_from_center)
    point5_to_remove = numpy.where(numpy.abs(dists_from_center)<0.8*max_dist)[0]
    return point5_to_remove

def createPseudoBCQuadNQuadIntra__(a, owners, levels, halo_levels, neighbours, cranges, dimPb=3):
    point_list_small = []
    point_list_big = []
    indices_owners = []

    for PL in range(len(owners)):
        own = owners[PL]
        nei = neighbours[PL]
        own_lev = levels[own]
        nei_lev = levels[nei]
        if nei > -1:
            if own_lev != nei_lev:
                point_list_small.append(PL+1)
                point_list_big.append(PL+1)
                indices_owners.append(own)
                indices_owners.append(nei)
    if len(point_list_small) > 0:
        zsnc_small_internal = createQuadSurfaceFromNgonPointListSmallFace__(a, point_list_small)
    else:
        zsnc_small_internal = createEmptyQuadZone__()
    if len(point_list_big) > 0:
        zsnc_big_internal = createQuadSurfaceFromNgonPointListBigFace__(a, cranges, indices_owners, dimPb=dimPb)
    else:
        zsnc_big_internal = createEmptyQuadZone__()
    zone_nonconformal_in_proc = T.join(zsnc_big_internal, zsnc_small_internal)
    return zone_nonconformal_in_proc

def createPseudoBCQuadNQuadInter__(a, owners, levels, halo_levels, neighbours, cranges, dimPb=3):
    point_list_commpatch = []
    zgc_nodes = Internal.getNodesFromType(a, "GridConnectivity1to1_t")
    for zgc_node in zgc_nodes:
        PL = Internal.getNodeFromName(zgc_node, "PointList")[1]
        point_list_commpatch.append(PL)

    point_list_small = []
    point_list_big = []
    for nei_proc in range(len(zgc_nodes)):
        PL_nei_proc = point_list_commpatch[nei_proc]
        for i in range(len(PL_nei_proc)):
            PL = PL_nei_proc[i]
            own = owners[PL-1]
            own_lev = levels[own]
            nei_lev = halo_levels[nei_proc][i]
            if own_lev < nei_lev:
                point_list_big.append(PL)
            elif own_lev > nei_lev:
                point_list_small.append(PL)
    if len(point_list_small)>0:
        zsnc_small_MPI = createQuadSurfaceFromNgonPointListSmallFace__(a, point_list_small)
    else:
        zsnc_small_MPI = createEmptyQuadZone__()

    if len(point_list_big)>0:
        point_list_big = numpy.array(point_list_big)
        indices_owners = owners[point_list_big-1]
        zsnc_big_MPI = createQuadSurfaceFromNgonPointListBigFace__(a, cranges, indices_owners, dimPb)
    else:
        zsnc_big_MPI = createEmptyQuadZone__()

    zone_nonconformal_between_procs = T.join(zsnc_big_MPI, zsnc_small_MPI)
    return zone_nonconformal_between_procs

def reorderNodesInCanonicalOrderForBigFace2D__(conn_2faces):
    point0=None; point1=None; point2=None; point3=None
    unique, counts = numpy.unique(conn_2faces, return_counts=True)
    indices_count_2 = numpy.argwhere(counts==2)
    indices_count_2 = indices_count_2.reshape(2)
    indices_count_1 = numpy.argwhere(counts==1)
    indices_count_1 = indices_count_1.reshape(4)
    points45 = unique[indices_count_2]
    corners_sort = unique[indices_count_1]
    point0 = corners_sort[0] # small index
    if point0 in conn_2faces[0]:
        face0 = 0
        face1 = 1
    else:
        face0 = 1
        face1 = 0
    conn_face0 = conn_2faces[face0]
    pos_point0 = numpy.where(conn_face0==point0)[0][0]

    if conn_face0[(pos_point0+1)%4] in points45:
        point4 = conn_face0[(pos_point0+1)%4]
        point5 = conn_face0[(pos_point0+2)%4]
        point3 = conn_face0[(pos_point0+3)%4]
    else:
        point4 = conn_face0[(pos_point0-1)%4]
        point5 = conn_face0[(pos_point0-2)%4]
        point3 = conn_face0[(pos_point0-3)%4]

    conn_face1 = conn_2faces[face1]
    pos_point4 = numpy.where(conn_face1==point4)[0][0]

    if conn_face1[(pos_point4+1)%4] in points45:
        point2 = conn_face1[(pos_point4+2)%4]
        point1 = conn_face1[(pos_point4+3)%4]
    else:
        point2 = conn_face1[(pos_point4-2)%4]
        point1 = conn_face1[(pos_point4+1)%4]

    if point1>point3:
        tmp = point1
        point1 = point3
        point3 = tmp
    return [point0, point1, point2, point3]

def reorderNodesInCanonicalOrderForBigFace3D__(conn_4faces):
    point0 = None; point1 = None; point2 = None; point3 = None
    unique, counts = numpy.unique(conn_4faces, return_counts=True)
    index_count_4 = numpy.argwhere(counts==4)[0][0]
    indices_count_1 = numpy.argwhere(counts==1)
    indices_count_1 = indices_count_1.reshape(4)
    point8 = unique[index_count_4]
    corners = unique[indices_count_1]

    corner_points = []
    pos_corner_points = []
    for EC in conn_4faces:
        pos8 = numpy.where(EC==point8)[0][0]
        pos_corner_point = (pos8 + 2) % 4
        pos_corner_points.append(pos_corner_point)
        corner_points.append(EC[pos_corner_point])

    elt0 = numpy.argmin(corner_points)
    point0 = corner_points[elt0]
    pos_corner_in_elt0 = pos_corner_points[elt0]

    point4 = conn_4faces[elt0][(pos_corner_in_elt0+1)%4]
    point7 = conn_4faces[elt0][(pos_corner_in_elt0-1)]

    elt1 = numpy.where(conn_4faces==point4)[0]
    elt1 = elt1[elt1!=elt0][0]

    point1 = corner_points[elt1]
    #pos_corner_in_elt1 = pos_corner_points[elt1]

    point5 = list(set(conn_4faces[elt1])-set([point4, point8, point1]))[0]

    elt2 = numpy.where(conn_4faces==point5)[0]
    elt2 = elt2[elt2!=elt1][0]

    point2 = corner_points[elt2]
    #pos_corner_in_elt2 = pos_corner_points[elt2]

    point6 = list(set(conn_4faces[elt2])-set([point5,point8,point2]))[0]
    elt3 = list(set([0, 1, 2, 3])-set([elt0, elt1, elt2]))[0]
    point3 = list(set(conn_4faces[elt3])-set([point6, point7, point8]))[0]
    return [point0, point1, point2, point3]

def createEmptyQuadZone__():
    zone = Internal.newZone(name="empty", zsize=[[0,0]], ztype="Unstructured")
    gc = Internal.newGridCoordinates(parent=zone)
    Internal.newDataArray('CoordinateX', value=numpy.empty(0), parent=gc)
    Internal.newDataArray('CoordinateY', value=numpy.empty(0), parent=gc)
    Internal.newDataArray('CoordinateZ', value=numpy.empty(0), parent=gc)
    elt = Internal.newElements(name="GridElements", etype=7, econnectivity=numpy.empty(0), erange=[1, 0], eboundary=0, parent=zone)
    return zone

def _createQuadConnectivityFromNgonPointList__(a_hexa, a, PL, bcname, bctype):
    a = Internal.getZones(a)[0] # get first zone
    faces = Internal.getNGonNode(a)
    #vol_cells = Internal.getNFaceNode(a)

    EC_faces = Internal.getNodeFromName(faces, "ElementConnectivity")[1]
    offset_faces = Internal.getNodeFromName(faces, "ElementStartOffset")[1]
    length_faces = offset_faces[1:] - offset_faces[:-1]

    coords_x = Internal.getNodeFromName(a, "CoordinateX")[1]
    coords_y = Internal.getNodeFromName(a, "CoordinateY")[1]
    coords_z = Internal.getNodeFromName(a, "CoordinateZ")[1]

    # --- Initialisation ---
    estimated_len = len(PL) * 4
    new_connectivity = numpy.zeros(estimated_len, dtype=Internal.E_NpyInt)
    idx_new = 0

    # --- Boucle optimisée ---
    # Face indices à traiter
    PL2 = numpy.array(PL)

    # Longueurs des faces sélectionnées
    face_lengths = length_faces[PL2 - 1]

    # Masque des faces à 4 noeuds
    quad_mask = face_lengths == 4
    non_quad_mask = ~quad_mask

    # Indices quads et non quads
    quad_indices = PL2[quad_mask]
    non_quad_indices = PL2[non_quad_mask]

    # Préallocation (optimiste)
    new_connectivity = numpy.zeros(len(PL2) * 4, dtype=Internal.E_NpyInt)
    idx_new = 0

    # --- 1. Traitement des faces quad
    for idx in quad_indices:
        start = offset_faces[idx - 1]
        new_connectivity[idx_new : idx_new + 4] = EC_faces[start : start + 4]
        idx_new += 4

    # --- 2. Traitement des faces non quad ---
    for idx in non_quad_indices:
        start = offset_faces[idx - 1]
        n_nodes = length_faces[idx - 1]
        nodes = EC_faces[start : start + n_nodes]

        xyz = numpy.vstack((coords_x[nodes - 1], coords_y[nodes - 1], coords_z[nodes - 1]))
        center = (xyz.max(axis=1) + xyz.min(axis=1)) / 2
        dist = numpy.sqrt(numpy.sum((xyz - center[:, numpy.newaxis])**2, axis=0))
        keep_mask = dist >= 0.8 * dist.max()

        kept = nodes[keep_mask]
        count = len(kept)
        new_connectivity[idx_new : idx_new + count] = kept
        idx_new += count

    # --- Ajout des nouveaux éléments à la zone ---
    zone = Internal.getZones(a_hexa)[0]
    elt_nodes = Internal.getNodesFromType1(zone, "Elements_t")
    last_id = Internal.getNodeFromName(elt_nodes[-1], "ElementRange")[1][1]

    Internal.newElements(
        name=bcname,
        etype=7,
        econnectivity=new_connectivity[:idx_new],
        erange=[last_id + 1, last_id + len(PL)],
        eboundary=0,
        parent=zone)
    C._addBC2Zone(zone, bcname, bctype, elementRange=[last_id + 1, last_id + len(PL)])
    return None

def _createBCNearMatch__(a_hexa, bcnearmatch):
    z = Internal.getZones(a_hexa)
    if Internal.getValue(bcnearmatch)[0][1] > 0:
        f = P.exteriorFaces(z[0])
        hook = C.createHook(f, "elementCenters")
        ids = C.identifyElements(hook, bcnearmatch, tol=__TOL__)

        ids = ids[ids[:] > -1]
        ids = ids.tolist()
        ids = [ids[i]-1 for i in range(len(ids))]
        if len(ids)>0:
            zf = T.subzone(f,ids, type='elements')
            _addBC2Zone__(z[0], "QuadNQuad", "FamilySpecified:QuadNQuad", zf)
        C.freeHook(hook)
    return None

def _createBCStandard__(a_hexa, a):
    nodes_bcs = Internal.getNodesFromType(a, "BC_t")
    for node_bc in nodes_bcs:
        bctype = Internal.getValue(node_bc)
        bcname = Internal.getName(node_bc)
        PL = Internal.getNodeFromName(node_bc, "PointList")[1]
        _createQuadConnectivityFromNgonPointList__(a_hexa, a, PL, bcname, bctype)
    return None

def _addBC2Zone__(z, bndName, bndType, zbc):
    s = bndType.split(':')
    bndType1 = s[0]
    if len(s) > 1: bndType2 = s[1]
    else: bndType2 = ''

    # Analyse zone zbc
    dims = Internal.getZoneDim(zbc)
    neb = dims[2] # nbre d'elts de zbc

    eltType, nf = Internal.eltName2EltNo(dims[3]) # type d'elements de zbc
    # On cherche l'element max dans les connectivites de z
    maxElt = 0
    connects = Internal.getNodesFromType(z, 'Elements_t')
    for cn in connects:
        r = Internal.getNodeFromName1(cn, 'ElementRange')
        m = r[1][1]
        maxElt = max(maxElt, m)
    # on cree un nouveau noeud connectivite dans z1 (avec le nom de la zone z2)
    nebb = neb
    node = Internal.createUniqueChild(z, bndName, 'Elements_t', value=[eltType, nebb])
    Internal.createUniqueChild(node, 'ElementRange', 'IndexRange_t', value=[maxElt+1, maxElt+neb])
    oldc = Internal.getNodeFromName2(zbc, 'ElementConnectivity')[1]
    newc = numpy.copy(oldc)
    hook = C.createHook(z, 'nodes')
    ids = C.identifyNodes(hook, zbc)
    newc[:] = ids[oldc[:]-1]
    Internal.createUniqueChild(node, 'ElementConnectivity', 'DataArray_t', value=newc)

    zoneBC = Internal.createUniqueChild(z, 'ZoneBC', 'ZoneBC_t')
    if len(s)==1:
        info = Internal.createChild(zoneBC, bndName, 'BC_t', value=bndType)
    else: # familyspecified
        info = Internal.createChild(zoneBC, bndName, 'BC_t', value=bndType1)
        Internal.createUniqueChild(info, 'FamilyName', 'FamilyName_t',value=bndType2)

    Internal.createUniqueChild(info, 'GridLocation', 'GridLocation_t', value='FaceCenter')
    Internal.createUniqueChild(info, 'ElementRange', 'IndexRange_t', value=numpy.array([[maxElt+1, maxElt+neb]]))
    return None

def _addItemDict__(d, key, value):
    if key in d:
        d[key].append(value)
    else:
        d[key] = [value]
    return None

def checkBodyIntersection__(tb):
    bases = Internal.getBases(tb)
    for i in range(1, len(bases)):
        zi = T.join(Internal.getZones(bases[i]))
        for j in range(0, i):
            zj = T.join(Internal.getZones(bases[j]))
            if G.bboxIntersection(zi, zj) > 0: return True
    return False

def adaptMeshIBM(fileNameSkeleton, hmin, tb, toffset, dim=3, loadBalancing=False, opt=False, nboxes=0, blankCellsAlgo='xray', elementType='HEXA'):
    """Automatic AMR mesh adaptation."""

    from mpi4py import MPI # for MPI_Init
    import Generator.Mpi as Gmpi

    o, res = XC.loadAndSplitNGon(fileNameSkeleton)
    Cmpi.barrier()

    coarseXray = False
    lenMax = 0.0
    bbo = Gmpi.bbox(o)
    for i in range(dim): lenMax = max(bbo[i+3]-bbo[i], lenMax)
    if lenMax/hmin < 100: coarseXray = True

    # Check for intersected bases in tb
    bodyIntersection = checkBodyIntersection__(tb)

    # init. AdaptMesh
    gcells = res[6]
    gfaces = res[7]
    comm = res[1]
    if dim == 3: normal2D = None
    else: normal2D = numpy.array([0.0, 0.0, 1.0])
    hookAM = XC.AdaptMesh_Init(o, normal2D, comm=comm, gcells=gcells, gfaces=gfaces)

    # get new Offset lists for and tbox
    sortDictOffsetIBM = {}
    sortDictOffsetTbox = {}
    newOffsetsIBM = []
    newOffsetsTbox = []
    # -> dictOffset = {snear1:[OffsetzoneName1,OffsetzoneName2], snear2:[OffsetzoneName3,OffsetzoneName4]}
    # -> newOffsets = [[Offsetzone1,Offsetzone2], [Offsetzone3,Offsetzone4]]

    # combine zones with the same snear
    for z in Internal.getZones(toffset):
        if 'Tbox' in z[0]:
            hminLocal = Internal.getValue(Internal.getNodeFromName2(z, 'snear'))
            _addItemDict__(sortDictOffsetTbox, hminLocal, z[0])
        else:
            hminLocal = Internal.getValue(Internal.getNodeFromName2(z, 'snear'))
            _addItemDict__(sortDictOffsetIBM, hminLocal, z[0])

    # Needed for tbox & tboxSnear cases
    sortDictOffsetIBM=dict(sorted(sortDictOffsetIBM.items()))
    sortDictOffsetTbox=dict(sorted(sortDictOffsetTbox.items()))

    for snearLocal in sortDictOffsetIBM:
        tmpOffset = []
        for tt in sortDictOffsetIBM[snearLocal]: tmpOffset.append(Internal.getNodeFromName(toffset, tt))
        newOffsetsIBM.append(tmpOffset)

    for snearLocal in sortDictOffsetTbox:
        tmpOffset = []
        for tt in sortDictOffsetTbox[snearLocal]: tmpOffset.append(Internal.getNodeFromName(toffset, tt))
        newOffsetsTbox.append(tmpOffset)

    # init. offset lists
    offset_nbases = [len(newOffsetsIBM), len(newOffsetsTbox)]
    offset_names = ['IBM body', 'tbox'] # for I/O purposes only
    offset_zones = [newOffsetsIBM, newOffsetsTbox]
    offset_inside = [Internal.getZones(tb)]
    if nboxes > 0: offset_inside.append(None)

    noffsets = max(offset_nbases) # max offset for all the bases

    for level in range(noffsets-1, -1, -1):
        if Cmpi.master: print('\n------------------------> Adapt Offset level %d ... start'%level, flush=True)
        for nob in range(1 + min(1,nboxes)): # nob = 0(IBM), 1(tbox - if it exists))
            # if level (offset) is greater than the num. offset for nob - we continue to the next offset number
            if level > offset_nbases[nob]-1: continue
            if Cmpi.master: print("~~~~~~~~~~Base %s AdaptMesh...start"%offset_names[nob], flush=True)

            offsetLocal = offset_zones[nob][level][0]
            hx = Internal.getValue(Internal.getNodeFromName2(offsetLocal, 'snear'))
            adaptPass = 0
            adapting = True

            while adapting:
                Ncells = Cmpi.getNCells(o)
                C._initVars(o, 'centers:indicator', 0.)

                # loop through the offsets in the list for base=nob and offset level=i
                for offsetLocal in offset_zones[nob][level]:
                    # Needed for tbox & tboxSnear cases
                    hminLocal = Internal.getValue(Internal.getNodeFromName2(offsetLocal, 'snear'))
                    hx = min(hx, hminLocal)
                    # body offset: tag the region between the body & the offset
                    # tbox offset: tag the region enclosed by the offset
                    # offset1: cgns base of tb or tbox (tag outside)
                    # offset2: offset (tag inside)
                    o = tagInsideOffset__(o, offset1=offset_inside[nob], offset2=offsetLocal, dim=dim, h_target=hminLocal, opt=opt, noffsets=level, coarseXray=coarseXray, blankCellsAlgo=blankCellsAlgo)
                    C._initVars(o, "{centers:indicator} = {centers:indicator} + {centers:indicatorTmp}")
                    C._rmVars(o, ["centers:indicatorTmp"])

                if bodyIntersection:
                    if Cmpi.master: print('Warning: Bases in tb intersect - recursive tagOutsideBody to avoid refining the intersection of the bases...', flush=True)
                    for base in Internal.getBases(tb):
                        o = tagOutsideBody__(o, body=base, dim=dim, coarseXray=coarseXray, blankCellsAlgo=blankCellsAlgo)
                        C._initVars(o, "{centers:indicator} = {centers:indicator} * {centers:indicatorTmp}")
                        C._rmVars(o, ["centers:indicatorTmp"])

                # tag cellN=0 the region enclosed inside the body - need to avoid adapting inside the body when the tbox cuts the body
                o = tagOutsideBody__(o, body=offset_inside[0], dim=dim, h_target=hx, opt=opt, noffsets=level, coarseXray=coarseXray, blankCellsAlgo=blankCellsAlgo)
                C._initVars(o, "{centers:indicator} = {centers:indicator} * {centers:indicatorTmp}")
                C._rmVars(o, ["centers:indicatorTmp"])

                # AdaptMesh -> 0: no refinement & >=1: refinement
                # To avoid unexpected behaviors the indicator needs to be binary -> 0: no refinement & 1: refinement
                C._initVars(o, "{centers:indicator} = ({centers:indicator} >= 1)")

                indicMax = Cmpi.getMaxValue(o, "centers:indicator")
                if indicMax < 1. or (level == 0 and adaptPass > 0 and nob == 0): # break
                    adapting = False
                    C._rmVars(o, ["centers:indicator"])
                else:
                    if Cmpi.master: print("......Recursive AdaptMesh:: npass %d...start"%adaptPass, flush=True)
                    f = Internal.getNodeFromName(o, 'indicator')[1]
                    REF = f.astype(dtype=Internal.E_NpyInt)
                    XC.AdaptMesh_AssignRefData(hookAM, REF)
                    # [TODO] check if 4 cells is a global limit
                    # it was found that at least 4 cells are required if not the PT-Scotch partitioning can have partitions with 0 cells. This is empirical and subject to change as the sample
                    # size of the test cases increases
                    if loadBalancing and Ncells//Cmpi.size > 3 and adaptPass < 1: XC.AdaptMesh_LoadBalance(hookAM)
                    XC.AdaptMesh_Adapt(hookAM)
                    o = XC.AdaptMesh_ExtractMesh(hookAM, conformize=1)
                    o = Internal.getZones(o)[0]
                    if False: Cmpi.convertPyTree2File(o,'check_AdaptMesh%d_pass%d.cgns'%(i,adaptPass)) # Leave here for now. very useful for debugging
                    if Cmpi.master: print("......Recursive AdaptMesh:: npass %d...end"%adaptPass, flush=True)
                    adaptPass += 1

            if Cmpi.master: print("~~~~~~~~~~Base %s AdaptMesh...end"%offset_names[nob], flush=True)

    if Cmpi.master: print('------------------------> Adapt Offset level %d ... end'%level, flush=True)

    o = XC.AdaptMesh_ExtractMesh(hookAM, conformize=1) #ok - base per proc
    o = Internal.getZones(o)[0]
    owners = XC.AdaptMesh_ExtractOwners(hookAM)
    levels = XC.AdaptMesh_ExtractCellLevels(hookAM)
    halo_levels = XC.AdaptMesh_ExtractHaloCellLevels(hookAM)
    neighbours = XC.AdaptMesh_ExtractNeighbours(hookAM)
    cranges = XC.AdaptMesh_ExtractCellRanges(hookAM)
    t = XC.AdaptMesh_ExtractMesh(hookAM, conformize=0)
    XC.AdaptMesh_Exit(hookAM)

    # BCs
    if elementType == 'HEXA':
        zone_nonconformal_inter = createPseudoBCQuadNQuadInter__(o, owners, levels, halo_levels, neighbours, cranges, dimPb=dim)
        zone_nonconformal_intra = createPseudoBCQuadNQuadIntra__(o, owners, levels, halo_levels, neighbours, cranges, dimPb=dim)
        zone_nonconformal = T.join(zone_nonconformal_inter, zone_nonconformal_intra)
        _createBCNearMatch__(t, zone_nonconformal)
    _createBCStandard__(t, o)
    del o

    Cmpi._setProc(t, Cmpi.rank)
    return t

#==================================================================
# Main function for Generator.AMR - Generate the AMR mesh for IBMs.
# Steps:    1) check input parameters (getIBMInfo), 
#           2) generate coarse background grid (generateIBMCoarseMesh)
#           3) generate offset surfaces (generateOffsetIBM),
#           4) mesh adaptation (adaptMeshIBM).
#
# IN: 
#   tb (tree): geometry tree (IBM bodies)
#   toffset (tree, optional): precomputed offset surfaces
#   levelMax (int): maximum number of refinement levels (0 = automatic)
#   vmins (int or list): vmin (number of cells per direction) per level per base (default 11)
#   snears (float or list): snear (minimum cell spacing) per zone per base (default 0.01)
#   dfars (float or list): farfield distance from the bodies (default 10)
#   dim (2 or 3): problem dimension
#   check (boolean): if True, write intermediate files for checking
#   opt (boolean): if True, coarsen the tb surface with mmgs to speed up offset generation
#   loadBalancing (boolean): if True, load-balance operation after each adaptation
#   octreeMode (0 or 1): octree generation mode (0: dfar is exact and snear varies, 1: the opposite)
#   localDir (str): working directory for reading/writing files (default './')
#   tbox (tree, optional): refinement boxes
#   vminsTbox (int or list): vmin for the refinement boxes (default 3)
#   blankCellsAlgo (str): blanking algorithm ('xray' or 'tri')
#   tIn (tree, str or None): input background grid (tree or file name)
#   elementType (str): output mesh element type ('HEXA' or 'NGON')
#   verbose (int): verbosity level (0: no print, 1: print intermediate step info, 2: print debug info)
#   **kwargs: 
#       tbExtSym (str, optional): expert/debug symmetry extension file
#       numMinDxLarge (int, optional): minimum number of cells at the largest Dx (default 1)
#       fileNameSkeleton (str, optional): file name of the skeleton mesh (default 'skeleton.cgns')
# OUT: 
#   t (tree): AMR mesh - one zone per base, one base per processor
#==================================================================
def generateAMRMesh(tb, toffset=None, levelMax=0, vmins=11, snears=0.01, dfars=10, dim=3, check=False,
                    opt=False, loadBalancing=False, octreeMode=0, localDir='./', tbox=None, vminsTbox=3,
                    blankCellsAlgo='xray', tIn=None, elementType='HEXA', verbose=1, **kwargs):
    """Generate AMR mesh for IBMs."""

    # debug parameters
    tbExtSym = kwargs.get('tbExtSym', None)
    numMinDxLarge = kwargs.get('numMinDxLarge', 1)
    fileNameSkeleton = kwargs.get('fileNameSkeleton', 'skeleton.cgns')

    # fileNameSkeleton
    fileNameSkeleton = os.path.join(localDir, fileNameSkeleton)

    # element type
    if elementType not in ['HEXA', 'NGON']:
        raise ValueError('generateAMRMesh: elementType only accepts values of HEXA or NGON.')
        Cmpi.abort(errorcode=1)

    # levelMax (not required)
    #  a) If levelMax=0 the max # of levels will be automatically determined for a best fit.
    #  b) If levelMax/=0 :
    #     1) if levelMax > max automatic # determined (autoMaxLevel) -> levelMax = autoMaxLevel
    #     2) if levelMax < autoMaxLevel -> farfield grid will be finer than that with autoMaxLevel
    if levelMax < 1 and Cmpi.master:
        print('generateAMRMesh: levelMax < 1. Using automatic number of refinement levels \
            (with optimal number of Offsets for least number of cells.)', flush=True)

    # numMinDxLarge (default = 1)
    # min. number of cells at the largest Deltax between the first refinement
    # & the domain boundary conditions
    # e.g. numMinDxLarge = 1
    #      |   |   |
    #      |   |---|
    #      |   |   |
    # e.g. numMinDxLarge = 2
    #      |   |   |   |
    #      |   |   |---|
    #      |   |   |   |
    if numMinDxLarge < 1 and Cmpi.master:
        numMinDxLarge = 1
        print('generateAMRMesh: the minimum number of cells in any direction for the maximum \
            cell size (numMinDxLarge) cannot be less than 1. Setting numMinDxLarge to 1.', flush=True)

    Cmpi.trace('AMR Mesh Generation...start', master=True)

    #============================================
    # STEP 1: Check input & make modifs if needed
    #============================================
    tbNoSym, tbWithBox, tbWithBoxNoSym, tbExtSym, nbases, nboxes, vmins, snears, snearsTb = getIBMInfo(
        tb, tbox, tbExtSym, vmins, vminsTbox, snears,
        dim=dim, levelMax=levelMax, verbose=verbose)

    #============================
    # STEP 2: Generate back. grid
    #============================
    o, dfars, vmins, snears, hmin, tCartIn = generateIBMCoarseMesh(
        tb, tbWithBoxNoSym, nbases, dfars, vmins, snears, snearsTb,
        dim=dim, levelMax=levelMax, octreeMode=octreeMode, numMinDxLarge=numMinDxLarge, tIn=tIn, fileNameSkeleton=fileNameSkeleton)

    #============================
    # STEP 3: Generate offsets
    #============================
    if toffset is None:
        toffset = generateOffsetIBM(
            tbWithBox, nbases, nboxes, dfars, vmins, snears, 
            dim=dim, opt=opt, tbExtSym=tbExtSym, blankCellsAlgo=blankCellsAlgo, tCartIn=tCartIn, verbose=verbose)
        if check and Cmpi.master: C.convertPyTree2File(toffset, os.path.join(localDir, 'offset.cgns'))

    #============================
    # STEP 4: Mesh adaptation
    #============================
    t = adaptMeshIBM(
        fileNameSkeleton, hmin, tbNoSym, toffset, 
        dim=dim, loadBalancing=loadBalancing, opt=opt, nboxes=nboxes, blankCellsAlgo=blankCellsAlgo, elementType=elementType)

    Cmpi.trace('AMR Mesh Generation...end', master=True)
    return t # requirement for X_AMR (one zone per base, one base per proc)

#==================================================================
# Background grid generation for the tIn input of generateAMRMesh
#
# IN: 
#   tb (tree): geometry tree (IBM bodies)
#   levelMax (int): maximum number of refinement levels (0 = automatic)
#   snears (float or list): snear (minimum cell spacing) of the bodies
#   dim (2 or 3): problem dimension
#   dictGridCart (dict, optional): Cartesian grid dict parameters ('gridType', 'cartbgExtent', 'cartbgBC', 'matchExtent', 'extrude')
#   verbose (int): verbosity level (0: no print, 1: print intermediate step info, 2: print debug info)
# OUT: 
#   o (tree): background grid (NGON format)
#   newLevelMax (int): updated number of refinement levels
#==================================================================
def generateSkeletonMeshCart__(tb, dictGridCart, snearsFlat, dim, levelSkel):
    # This clips the upper limit on the number of offset level to the input value.
    # This is needed to bypass G.adaptOctree that can be very expensive when we need a fine background (outside the offset levels) grid.
    forceUpperLimitOffset = True
    if levelSkel < 1:
        levelSkel = 50 # max value
        forceUpperLimitOffset = False

    cartbgExtent = dictGridCart['cartbgExtent']
    cartbgBC = dictGridCart['cartbgBC']
    matchExtent = dictGridCart['matchExtent']
    extrude = dictGridCart['extrude']

    # Max length of the edges of the background Cartesian grid
    nCellsCartesian = [0, 0, 0]
    lengthBG = [1, 1, 1]
    for i in range(dim): lengthBG[i] = (cartbgExtent[i+3]-cartbgExtent[i])

    # The highest # of AMR levels corresponds to the min(snear) and max(edge length)
    # Cannot use dfar as it is possible the tb intersects the edges/faces of the background grid domain
    snearMin = min(snearsFlat)
    lengthBGMin = min(lengthBG[1], lengthBG[0]); lengthBGMax = max(lengthBG[1], lengthBG[0]);
    if extrude:
        # determine levelSkel for the x-z plane - disregarding the y direction - needed for the y-extruded case
        lengthBGMin = lengthBG[0]; lengthBGMax = lengthBG[0]
    if dim == 3: lengthBGMin=min(lengthBGMax, lengthBG[2]); lengthBGMax=max(lengthBGMax, lengthBG[2])

    levelSkelLoc = int(math.log2(lengthBGMax/snearMin))+1
    if not forceUpperLimitOffset: levelSkel = max(levelSkel, levelSkelLoc) # security so that levelSkel is not too small
    else: levelSkel = min(levelSkel, levelSkelLoc)

    snearloc = 2**levelSkel*snearMin
    while snearloc > lengthBGMin/8: # security so that levelSkel is not too big - at least
        snearloc /= 2.
        levelSkel -= 1
    tolYdirection = 1.1
    if extrude: # Deltax_i needs to the same in each direction - check how many large Dx fit in the y-direction
        multipleYdirection = (lengthBG[1]*tolYdirection)//snearloc

        # security so that levelSkel is not too big
        if multipleYdirection < 1:
            multipleYdirection = 1
            while snearloc > multipleYdirection*lengthBG[1]*tolYdirection:
                snearloc  /= 2.; levelSkel -= 1

        # to get as close as possible to the target extruded length
        while lengthBG[1]-multipleYdirection*snearloc > lengthBG[1]*0.05:
            snearloc  /= 2.; levelSkel -= 1
            multipleYdirection = (lengthBG[1]*tolYdirection)//snearloc

        translateTmp = multipleYdirection*snearloc-lengthBG[1]
        cartbgExtent[1]-=translateTmp/2
        cartbgExtent[4]+=translateTmp/2
        lengthBG[1] = cartbgExtent[4]-cartbgExtent[1]

    for i in range(dim): nCellsCartesian[i] = int(lengthBG[i]/snearloc)

    if dim == 2: cartbgExtent[2] = C.getMaxValue(tb, 'GridCoordinates')[2]

    o = G.cart((cartbgExtent[0], cartbgExtent[1], cartbgExtent[2]),
               (snearloc, snearloc, snearloc),
               (nCellsCartesian[0]+1, nCellsCartesian[1]+1, nCellsCartesian[2]+1))

    while C.getNCells(o) < Cmpi.size:
        # when the background grid has less # of cells than the Cmpi.size the load and split during the adaptMesh
        # yields procs with 0 cells. This is a safeguard to avoid this.
        if Cmpi.master:
            print("generateCartBackgroundGrid: WARNING - Background Mesh Modification !", flush=True)
            print("generateCartBackgroundGrid: The background has been divided due to Nmpi (%d) > Ncells (%s)"%(Cmpi.size, C.getNCells(o)), flush=True)

        nCellsCartesian[0] *= 2
        nCellsCartesian[1] *= 2
        snearloc /= 2

        if dim == 3: nCellsCartesian[2] *= 2

        o = G.cart((cartbgExtent[0], cartbgExtent[1], cartbgExtent[2]),
                   (snearloc, snearloc, snearloc),
                   (nCellsCartesian[0]+1, nCellsCartesian[1]+1, nCellsCartesian[2]+1))
    for i in range(dim):
        if matchExtent[i+3]:
            maxVal = C.getMaxValue(o, 'GridCoordinates')[i]
            if i == 0: T._translate(o, (cartbgExtent[i+3]-maxVal, 0., 0.))
            elif i == 1: T._translate(o, (0., cartbgExtent[i+3]-maxVal, 0.))
            else: T._translate(o, (0., 0., cartbgExtent[i+3]-maxVal))
    if dim == 2: T._addkplane(o)

    # BCs
    C._addBC2Zone(o,cartbgBC[0], cartbgBC[0],'imin'); C._addBC2Zone(o,cartbgBC[3], cartbgBC[3], 'imax')
    C._addBC2Zone(o,cartbgBC[1], cartbgBC[1],'jmin'); C._addBC2Zone(o,cartbgBC[4], cartbgBC[4], 'jmax')

    if dim == 2:
        C._addBC2Zone(o,'BCSymmetryPlane', 'BCSymmetryPlane', 'kmin')
        C._addBC2Zone(o,'BCSymmetryPlane', 'BCSymmetryPlane', 'kmax')
    else:
        C._addBC2Zone(o,cartbgBC[2], cartbgBC[2],'kmin')
        C._addBC2Zone(o,cartbgBC[5], cartbgBC[5],'kmax')

    o = C.convertArray2NGon(o)
    o = G.close(o)
    Internal._adaptNGon32NGon4(o)
    return o, levelSkel

def generateCartBackgroundGrid(tb, levelMax=0, snears=0.01, dim=3, dictGridCart=None, verbose=1, **kwargs):
    """Generate Cartesian background grid as an input for automatic AMR mesh generation."""

    # levelMax is not required.
    #  a) If levelMax=0 the max # of levels will be automatically determined for a best fit.
    #  b) If levelMax/=0 :
    #     1) if levelMax > max automatic # determined (autoMaxLevel) --> levelMax = autoMaxLevel
    #     2) if levelMax < autoMaxLevel --> farfield grid will be finer than that with autoMaxLevel
    if levelMax < 1 and Cmpi.master:
        print('generateCartBackgroundGrid: levelMax < 1. Using automatic number of refinement levels \
            (with optimal number of Offsets for least number of cells.)', flush=True)

    # snears & nbases for the input tb only.
    # NumBase is only the num. of 'real' bodies
    snears = checkSnears__(tb, snears)
    snearsFlat = [item for sub in snears for item in sub] # needed for G.octree

    if Cmpi.master and verbose > 1:
        print('snears = %1.2e'%snears, flush=True)
        print('snearsFlat = %1.2e'%snearsFlat, flush=True)

    if dictGridCart is None: dictGridCart = {'gridType': 'octree'}
    if dictGridCart['gridType'] == 'cartesian':
        if 'cartbgExtent' not in dictGridCart: dictGridCart['cartbgExtent'] = [-100, -100, -100, 100, 100, 100]
        if 'cartbgBC' not in dictGridCart: dictGridCart['cartbgBC'] = ['BCFarfield', 'BCFarfield', 'BCFarfield', 'BCFarfield', 'BCFarfield', 'BCFarfield']
        if 'matchExtent' not in dictGridCart: dictGridCart['matchExtent'] = [True, True, True, False, False, False]
        if 'extrude' not in dictGridCart: dictGridCart['extrude'] = False

    # e.g. for dictGridCart
    #dictGridCart={
    #    'gridType': 'cartesian',
    #    'cartbgExtent': [-100, -100, -100, 100, 100, 100],
    #    'cartbgBC': ['BCFarfield', 'BCFarfield', 'BCFarfield', 'BCFarfield', 'BCFarfield', 'BCFarfield']
    #    'matchExtent': [False, False, False, True, True, False]
    #}

    # check to see if the sym bases have snear
    baseSYM = Internal.getNodesFromName1(tb,"SYM")
    if baseSYM:
        if Internal.getNodeFromName(baseSYM, 'snear'):
            raise ValueError('generateCartBackgroundGrid: background Grid Type=cartesian && IBM symmetry plane are currently not compatible. Exiting...')
            Cmpi.abort(errorcode=1)

    o, newLevelMax = generateSkeletonMeshCart__(tb, dictGridCart, snearsFlat, dim, levelMax)

    if newLevelMax != levelMax:
        if Cmpi.master and levelMax > 1:
            print('generateCartBackgroundGrid: input number of AMR levels too high - using automatic number of refinement levels instead', flush=True)
            print('generateCartBackgroundGrid: AMR levels: old levelMax = %d | new levelMax = %d'%(levelMax, newLevelMax), flush=True)
        levelMax = newLevelMax

    G._getVolumeMap(o)
    hmin_skel = (C.getMinValue(o, "centers:vol"))**(1/dim)
    hmin = hmin_skel * 2**(-levelMax)
    if Cmpi.master: print(" Minimum spacing = ", hmin, hmin_skel, flush=True)

    return o, newLevelMax
