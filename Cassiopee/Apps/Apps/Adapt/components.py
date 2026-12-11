import Converter.PyTree as C
import Converter.Internal as Internal
import Generator.PyTree as G
import Transform.PyTree as T
import Post.PyTree as P
import OCC.PyTree as OCC
import json

# build component in one go when everything is in CAD
def _buildComponent(configDict):
    """Build component (surface) start and back."""
    hook = OCC.readCAD("case.step")

    #======
    # start
    #======
    # surface mesh
    hmin, hmax, hausd = OCC.occ.analyseEdges(hook)
    if configDict["initialMesh"]["hmin"] is not None:
        hminp = configDict["initialMesh"]["hmin"]
    else:
        hminp = hmin*configDict["initialMesh"]["hminFactor"]
    if configDict["initialMesh"]["hmax"] is not None:
        hmaxp = configDict["initialMesh"]["hmax"]
    else:
        hmaxp = hmax*configDict["initialMesh"]["hmaxFactor"]
    if configDict["initialMesh"]["hausd"] is not None:
        hausdp = configDict["initialMesh"]["hausd"]
    else:
        hausdp = hausd*configDict["initialMesh"]["hausdFactor"]
    print(f"INFO: set hmin={hminp}, hmax={hmaxp}, hausd={hausdp}")
    t = OCC.meshAll(hook, hmin=hminp, hmax=hmaxp, hausd=hausdp)

    #  face tag
    FACES = Internal.getNodeFromName1(t, "FACES")
    zones = Internal.getZones(FACES)
    #for c, z in enumerate(zones):
    #    C._initVars(z, f"{{centers:__tag__}} = {c:d}")
    if len(zones) == 0:  # 2D
        EDGES = Internal.getNodeFromName1(t, "EDGES")
        zones = Internal.getZones(EDGES)
        zones = C.convertArray2Tetra(zones)
        #for c, z in enumerate(zones):
        #    C._initVars(z, f"{{centers:__tag__}} = {c:d}")

    # join in one zone
    z = T.join(zones)
    #z = G.close(z)
    #T._reorder(z, (+1,))
    C._rmVars(z, ["u", "v"])

    # get dim
    if Internal.getZoneDim(z)[3] == "BAR": dim = 2
    else: dim = 3

    # split back by face
    #mp = []
    #nface = C.getMaxValue(z, "centers:__tag__")
    #for i in range(int(nface)+1):
    #    zp = P.selectCells(z, "{centers:__tag__} == %d"%i)
    #    mp.append(zp)
    mp = zones

    # reidentifiy BC
    with open(".runData.json", "r", encoding="utf-8") as f:
        data = json.load(f)

    walls = [k for k in data if k.startswith("wall")]
    farfields = [k for k in data if k.startswith("farfield")]
    syms = [k for k in data if k.startswith("sym")]

    c = 0
    for w in walls:
        faces = data[w]
        for f in faces:
            mp[f-1][0] = f"wall{c}"; c += 1
    c = 0
    for w in farfields:
        faces = data[w]
        for f in faces:
            mp[f-1][0] = f"farfield{c}"; c += 1
    c = 0
    for w in syms:
        faces = data[w]
        for f in faces:
            mp[f-1][0] = f"sym{c}"; c += 1

    # get borders
    borders = z
    C._rmVars(borders, "FlowSolution")
    C.convertPyTree2File(borders, "borders.cgns") # for check

    # volume mesh
    # tetgen option T provoke distribution pbs in coda
    p = G.tetraMesher(borders, quality=1.1, maxh=-1)

    if dim == 2:
        T._reorder(p, (-1,))
        T._addkplane(p)

    # add BC
    for c, mm in enumerate(mp):
        if dim == 2: T._addkplane(mm)
        if mm[0].startswith('wall'):
            C._addBC2Zone(p, mm[0], "BCWall", subzone=mm)
        elif mm[0].startswith('farfield'):
            C._addBC2Zone(p, mm[0], "BCFarfield", subzone=mm)
        elif mm[0].startswith('sym'):
            C._addBC2Zone(p, mm[0], "BCSymmetryPlane", subzone=mm)

    if dim == 2:
        # recover symmetry planes
        e0 = P.exteriorFaces(p)
        e0 = C.breakConnectivity(e0)
        es1 = P.selectCells(e0, "{CoordinateZ}<%g"%(0.5), strict=True)
        es2 = P.selectCells(e0, "{CoordinateZ}>%g"%(1.-0.5), strict=True)
        c = 0
        for e in es1+es2:
            if C.getNPts(e) > 0:
                e[0] = "sym%d"%c
                C._addBC2Zone(p, "sym%d"%c, "BCSymmetryPlane", subzone=e); c += 1

    if dim == 2:
        # switch to Y/Z (necessary)
        yp = Internal.getNodeFromName(p, "CoordinateY")
        zp = Internal.getNodeFromName(p, "CoordinateZ")
        temp = zp[1]; zp[1] = yp[1]; yp[1] = -temp

    C.convertPyTree2File(p, "start.cgns")
    C.convertPyTree2File(p, "start.h5")

    #======
    # back
    #======
    # mesh surface
    if configDict["backMesh"]["hausd"] is not None:
        hausdp = configDict["backMesh"]["hausd"]
    else:
        hausdp = hausd*configDict["backMesh"]["hausdFactor"]
    t = OCC.meshAllOCC(hook, hausdp, 3.)

    # join in one zone (tag is done in component3)
    FACES = Internal.getNodeFromName1(t, "FACES")
    zones = Internal.getZones(FACES)
    #for c, z in enumerate(zones):
    #    C._initVars(z, f"{{centers:__tag__}} = {c:d}")
    if len(zones) == 0:  # 2D
        EDGES = Internal.getNodeFromName1(t, "EDGES")
        zones = Internal.getZones(EDGES)
        zones = C.convertArray2Tetra(zones)
        #for c, z in enumerate(zones):
        #    C._initVars(z, f"{{centers:__tag__}} = {c:d}")

    #z = T.join(zones)
    #z = G.close(z)
    #T._reorder(z, (-1,))

    mp = zones

    # reidentifiy BC
    with open(".runData.json", "r", encoding="utf-8") as f:
        data = json.load(f)

    walls = [k for k in data if k.startswith("wall")]
    farfields = [k for k in data if k.startswith("farfield")]
    syms = [k for k in data if k.startswith("sym")]

    c = 0
    for w in walls:
        faces = data[w]
        for f in faces:
            mp[f-1][0] = f"wall{c}"; c += 1
    c = 0
    for w in farfields:
        faces = data[w]
        for f in faces:
            mp[f-1][0] = f"farfield{c}"; c += 1
    c = 0
    for w in syms:
        faces = data[w]
        for f in faces:
            mp[f-1][0] = f"sym{c}"; c += 1

    zsav = Internal.copyTree(mp[0])
    z = mp[0]
    C._mergeConnectivities(mp) # merge points
    elts = Internal.getElementNodes(z)
    for c, e in enumerate(elts): # change connect names
        e[0] = mp[c][0]
    mp[0] = zsav

    zbc = Internal.newZoneBC(parent=z)

    start = 0
    for c, m in enumerate(mp):
        dim1 = Internal.getZoneDim(m)
        if 'wall' in m[0]: bctype = "BCWall"
        elif 'sym' in m[0]: bctype = "BCSymmetryPlane"
        else: bctype = "BCFarfield"
        bc = Internal.newBC(m[0], parent=zbc, btype=bctype)
        Internal.newPointRange(value=(start+1,start+dim1[2]), parent=bc)
        start += dim1[2]

    if dim == 2:
        # shift to XZ
        yp = Internal.getNodeFromName(z, "CoordinateY")
        zp = Internal.getNodeFromName(z, "CoordinateZ")
        temp = zp[1]
        zp[1] = yp[1]
        yp[1] = -temp

    C.convertPyTree2File(z, "back.cgns")

    # Add marker data to .runData.json
    with open(".runData.json", "r", encoding="utf-8") as f:
        data = json.load(f)

    wallfaces = []
    for w in walls: wallfaces += data[w]
    farfaces = []
    for w in farfields: farfaces += data[w]

    boundaryMarkers = {
        "wall": wallfaces,
        "far": farfaces,
    }

    n2 = len(mp)
    if dim == 2:
        boundaryMarkers["sym"] = list(range(n2+1, n2+3))
        n2 += 2
    boundaryMarkers["all"] = list(range(1, n2+1))
    data.update({
        "dim": dim,
        "boundaryMarkers": boundaryMarkers,
    })

    with open(".runData.json", "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4)

    return None

def _buildComponent1(configDict):
    """Build component1 (surface) start and back."""
    hook = OCC.readCAD("case.step")

    #======
    # start
    #======
    # surface
    hmin, hmax, hausd = OCC.occ.analyseEdges(hook)
    if configDict["initialMesh"]["hmin"] is not None:
        hminp = configDict["initialMesh"]["hmin"]
    else:
        hminp = hmin*configDict["initialMesh"]["hminFactor"]
    if configDict["initialMesh"]["hmax"] is not None:
        hmaxp = configDict["initialMesh"]["hmax"]
    else:
        hmaxp = hmax*configDict["initialMesh"]["hmaxFactor"]
    if configDict["initialMesh"]["hausd"] is not None:
        hausdp = configDict["initialMesh"]["hausd"]
    else:
        hausdp = hausd*configDict["initialMesh"]["hausdFactor"]

    t = OCC.meshAll(hook, hmin=hminp, hmax=hmaxp, hausd=hausdp)
    # join in one zone (tag is done in component3)
    FACES = Internal.getNodeFromName1(t, "FACES")
    zones = Internal.getZones(FACES)
    for c, z in enumerate(zones):
        C._initVars(z, f"{{centers:__tag__}} = {c:d}")

    if len(zones) == 0:  # 2D
        EDGES = Internal.getNodeFromName1(t, "EDGES")
        zones = Internal.getZones(EDGES)
        zones = C.convertArray2Tetra(zones)
        for c, z in enumerate(zones):
            C._initVars(z, f"{{centers:__tag__}} = {c:d}")

    z = T.join(zones)
    z = G.close(z)
    T._reorder(z, (+1,))
    C.convertPyTree2File(z, "start1.cgns")

    #======
    # back
    #======
    # surface
    if configDict["backMesh"]["hausd"] is not None:
        hausdp = configDict["backMesh"]["hausd"]
    else:
        hausdp = hausd*configDict["backMesh"]["hausdFactor"]

    t = OCC.meshAllOCC(hook, hausdp, 3.)
    # join in one zone (tag is done in component3)
    FACES = Internal.getNodeFromName1(t, "FACES")
    zones = Internal.getZones(FACES)
    for c, z in enumerate(zones):
        C._initVars(z, f"{{centers:__tag__}} = {c:d}")
    if len(zones) == 0:  # 2D
        EDGES = Internal.getNodeFromName1(t, "EDGES")
        zones = Internal.getZones(EDGES)
        zones = C.convertArray2Tetra(zones)
        for c, z in enumerate(zones):
            C._initVars(z, f"{{centers:__tag__}} = {c:d}")

    z = T.join(zones)
    z = G.close(z)
    T._reorder(z, (-1,))
    C.convertPyTree2File(z, "back1.cgns")
    return None

def _buildComponent2(configDict):
    """Build component2 (outer) back and start."""
    DFAR = configDict["initialMesh"]["dfar"]
    hook = OCC.readCAD("case.step")
    bbox = OCC.getBoundingBox(hook)
    OCC.freeHook(hook)

    # try to detect dimension
    if bbox[2] == 0. and bbox[5] == 0.: dim = 2
    else: dim = 3

    dx = bbox[3]-bbox[0]
    dy = bbox[4]-bbox[1]

    hook = OCC.createEmptyCAD()
    if dim == 3:
        dz = bbox[5]-bbox[2]
        P0 = (bbox[0]-DFAR, bbox[1]-DFAR, bbox[2]-DFAR)
        OCC._addBox(hook, P0, 2*DFAR+dx, 2*DFAR+dy, 2*DFAR+dz)
    else:
        P0 = (bbox[0]-DFAR, bbox[1]-DFAR, bbox[2])
        OCC._addSquare(hook, P0, 2*DFAR+dx, 2*DFAR+dy)

    #======
    # start
    #======
    t = OCC.meshAllOCC(hook, 0.005/10, 20.)
    if dim == 3:
        FACES = Internal.getNodeFromName1(t, "FACES")
        zones = Internal.getZones(FACES)
    else:
        EDGES = Internal.getNodeFromName1(t, "EDGES")
        zones = Internal.getZones(EDGES)
        zones = C.convertArray2Tetra(zones)
    for c, z in enumerate(zones):
        C._initVars(z, "{centers:__tag__} = %d"%c)
    z = T.join(zones)
    z = G.close(z)
    T._reorder(z, (-1,))
    C.convertPyTree2File(z, "start2.cgns")

    #======
    # back
    #======
    t = OCC.meshAllOCC(hook, 0.005/10, 20.)
    if dim == 3:
        FACES = Internal.getNodeFromName1(t, "FACES")
        zones = Internal.getZones(FACES)
    else:
        EDGES = Internal.getNodeFromName1(t, "EDGES")
        zones = Internal.getZones(EDGES)
        zones = C.convertArray2Tetra(zones)
    for c, z in enumerate(zones):
        C._initVars(z, "{centers:__tag__} = %d"%c)
    z = T.join(zones)
    z = G.close(z)
    T._reorder(z, (-1,))
    C.convertPyTree2File(z, "back2.cgns")
    return None

def _buildComponent3(configDict):
    """Combine _buildComponent1 and _buildComponent2 to obtain valid start and
    back meshes.
    """
    splitAngle1 = configDict["initialMesh"]["splitAngle"] # angle de split
    splitAngle2 = configDict["backMesh"]["splitAngle"]

    #===============================
    # start mesh (must have same bc)
    #===============================
    a = C.convertFile2PyTree("start1.cgns")
    C._rmVars(a, ["u", "v"])
    b = C.convertFile2PyTree("start2.cgns")
    C._rmVars(b, ["u", "v"])

    m1 = Internal.getZones(a)[0]
    if Internal.getZoneDim(m1)[3] == "BAR": dim = 2
    else: dim = 3

    # decoupage par sharp edges
    #m1p = T.splitSharpEdges(m1, alphaRef=splitAngle1)
    # decoupage par selectCells par face
    m1p = []
    nface = C.getMaxValue(m1, "centers:__tag__")
    for i in range(int(nface)+1):
        z = P.selectCells(m1, "{centers:__tag__} == %d"%i)
        m1p.append(z)
    # pas de decoupage
    #m1p = [m1]

    for c, m in enumerate(m1p): m[0] = f"wall{c}"
    m2 = Internal.getZones(b)[0]
    m2p = T.splitSharpEdges(m2, alphaRef=splitAngle2)
    for c, m in enumerate(m2p): m[0] = f"far{c}"
    zones = Internal.getZones(a)+Internal.getZones(b)
    borders = T.join(zones)
    C._rmVars(borders, "FlowSolution")

    C.convertPyTree2File(borders, "borders.cgns")

    # tetgen option T provoke distribution pbs in coda
    #p = G.tetraMesher(borders, quality=1.1, maxh=-1, optionString="T1.e-10")
    p = G.tetraMesher(borders, quality=1.1, maxh=-1)

    if dim == 2:
        T._reorder(p, (-1,))
        T._addkplane(p)

    pn1p = len(m1p)
    for c, m in enumerate(m1p):
        if dim == 2: T._addkplane(m)
        C._addBC2Zone(p, f"wall{c}", "BCWall", subzone=m)
    pn2p = len(m2p)
    for c, m in enumerate(m2p):
        if dim == 2: T._addkplane(m)
        C._addBC2Zone(p, f"far{c}", "BCFarfield", subzone=m)

    if dim == 2:
        # recover symmetry planes
        e0 = P.exteriorFaces(p)
        e0 = C.breakConnectivity(e0)
        es1 = P.selectCells(e0, "{CoordinateZ}<%g"%(0.5), strict=True)
        es2 = P.selectCells(e0, "{CoordinateZ}>%g"%(1.-0.5), strict=True)
        c = 0
        for e in es1+es2:
            if C.getNPts(e) > 0:
                e[0] = "sym%d"%c
                C._addBC2Zone(p, "sym%d"%c, "BCSymmetryPlane", subzone=e); c += 1

    if dim == 2:
        # switch Y/Z
        yp = Internal.getNodeFromName(p, "CoordinateY")
        zp = Internal.getNodeFromName(p, "CoordinateZ")
        temp = zp[1]
        zp[1] = yp[1]
        yp[1] = -temp

    C.convertPyTree2File(p, "start.cgns")
    C.convertPyTree2File(p, "start.h5")

    #==============================
    # back mesh (must have same BC)
    #==============================
    a = C.convertFile2PyTree("back1.cgns")
    b = C.convertFile2PyTree("back2.cgns")

    m1 = Internal.getZones(a)[0]
    # tag par decoupage sharp edges
    #m1p = T.splitSharpEdges(m1, alphaRef=splitAngle1)
    # tag par decoupage selectcells par no des faces
    nface = C.getMaxValue(m1, "centers:__tag__")
    m1p = []
    for i in range(int(nface)+1):
        z = P.selectCells(m1, "{centers:__tag__} == %d"%i)
        m1p.append(z)
    # pas de decoupage
    #m1p = [m1]

    n1p = len(m1p)
    for c, m in enumerate(m1p):
        m[0] = f"wall{c}"
    n2p = len(m2p)
    m2 = Internal.getZones(b)[0]
    m2p = T.splitSharpEdges(m2, alphaRef=splitAngle2)
    for c, m in enumerate(m2p):
        m[0] = f"far{c}"

    if pn1p != n1p or pn2p != n2p:
        print("Error: the number of bcs is different between start and back.")

    m1ps = Internal.copyTree(m1p[0]) # save
    z = m1p[0]
    C._mergeConnectivities(m1p+m2p)
    elts = Internal.getElementNodes(z)
    for c, e in enumerate(elts):
        if c < n1p: e[0] = f"wall{c}"
        else: e[0] = f"far{c-n1p}"
    m1p[0] = m1ps

    zbc = Internal.newZoneBC(parent=z)

    start = 0
    for c, m in enumerate(m1p):
        dim1 = Internal.getZoneDim(m)
        bc = Internal.newBC(f"wall{c}", parent=zbc, btype="BCWall")
        Internal.newPointRange(value=(start+1,start+dim1[2]), parent=bc)
        start += dim1[2]

    for c, m in enumerate(m2p):
        dim2 = Internal.getZoneDim(m)
        bc = Internal.newBC(f"far{c}", parent=zbc, btype="BCWall")
        Internal.newPointRange(value=(start+1,start+dim2[2]), parent=bc)
        start += dim2[2]

    #Internal.printTree(z)
    if dim == 2:
        yp = Internal.getNodeFromName(z, "CoordinateY")
        zp = Internal.getNodeFromName(z, "CoordinateZ")
        temp = zp[1]
        zp[1] = yp[1]
        yp[1] = -temp

    C.convertPyTree2File(z, "back.cgns")

    # Add marker data to .runData.json
    with open(".runData.json", "r", encoding="utf-8") as f:
        data = json.load(f)

    boundaryMarkers = {
        "wall": list(range(1, len(m1p)+1)),
        "far": list(range(len(m1p)+1, len(m1p) + len(m2p)+1)),
    }

    n2 = len(m1p) + len(m2p)
    if dim == 2:
        boundaryMarkers["sym"] = list(range(n2+1, n2+3))
        n2 += 2
    boundaryMarkers["all"] = list(range(1, n2+1))
    data.update({
        "dim": dim,
        "boundaryMarkers": boundaryMarkers,
    })

    with open(".runData.json", "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4)
    return None
