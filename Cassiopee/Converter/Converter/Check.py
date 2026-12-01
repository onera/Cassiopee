# - check -
"""Check pyTree integrity."""

from . import Internal
from . import PyTree as C
import numpy

# last is 78
CGNSTypes = {
    'CGNSTree_t':72,
    'CGNSLibraryVersion_t':1,
    'CGNSBase_t':0,
    'BaseIterativeData_t':20,
    'Zone_t':48,
    'Elements_t':52,
    'GridCoordinates_t':54,
    'FlowSolution_t':53,
    'ZoneGridConnectivity_t':64,
    'GridConnectivityProperty_t':65,
    'GridConnectivityType_t':66,
    'GridConnectivity1to1_t':67,
    'GridConnectivity_t':75,
    'Periodic_t':76,
    'OversetHoles_t':68,
    'ZoneIterativeData_t':69,
    'ZoneSubRegion_t':70,
    'ZoneType_t':71,

    'DataArray_t':3,
    'DataConversion_t':4,
    'DataClass_t':5,
    'Descriptor_t':6,
    'DimensionalExponents_t':7,
    'AdditionalExponents_t':8,
    'DimensionalUnits_t':9,
    'AdditionalUnits_t':10,
    'UserDefinedData_t':13,
    'DiscreteData_t':51,
    'Rind_t':50,
    'GridLocation_t':16,
    'Ordinal_t':17,
    'IndexArray_t':18,
    'IndexRange_t':19,
    '"int[IndexDimension]"':73,
    '"int"':74,

    'Axisymmetry_t':2,
    'AxisymmetryAxisVector_t':11,
    'AxisymmetryReferencePoint_t':12,

    'FamilyName_t':15,
    'AdditionalFamilyName_t':14,
    'Family_t':21,
    'FamilyBC_t':22,
    'FamilyBCDataSet_t':23,

    'GeometryReference_t':27,
    'GeometryEntity_t':28,
    'GeometryFile_t':29,
    'GeometryFormat_t':30,

    'ReferenceState_t':25,
    'RotatingCoordinates_t':31,
    'FlowEquationSet_t':32,
    'ChemicalKineticsModel_t':33,
    'EMConductivityModel_t':34,
    'EMElectricFieldModel_t':35,
    'GasModel_t':36,
    'GoverningEquations_t':37,
    'ThermalConductivityModel_t':38,
    'ThermalRelaxationModel_t':39,
    'TurbulenceClosure_t':40,
    'TurbulenceModel_t':41,
    'ViscosityModel_t':42,
    'ConvergenceHistory_t':43,
    'Gravity_t':44,
    'IntegralData_t':45,
    'ReferenceState_t':46,
    'SimulationType_t':47,
    'EquationDimension_t':78, # not SIDS (tolerate)

    'ArbitraryGridMotion_t':49,
    'RigidGridMotion_t':55,
    'TimeRigidMotion_t':77, # non standard

    'ZoneBC_t':56,
    'BC_t':57,
    'BCData_t':24,
    'BCDataSet_t':58,
    'BCProperty_t':59,
    'Area_t':60,
    'AreaType_t':61,
    'WallFunction_t':62,
    'WallFunctionType_t':63
}

#==============================================================================
# IN: t: pyTree to be checked
# IN: level: check level 0 (version node), 1 (node conformity),
# 2 (unique base name), 3 (unique zone name), 4 (unique BC name),
# 5 (BC ranges), 6 (BCMatch/NearMatch), 7 (FamilyZone and FamilyBCs),
# 8 (invalid CGNS Types), 9 (invalid connectivity),
# 10 (invalid field names), 11 NAN in fields, 12 name length
# if level=-n, perform check from 0 to n
# IN: verbose: print error messages when errors are found
# OUT: error = [problematic node, message]
#==============================================================================
def checkPyTree(t, level=-20, verbose=True):
    """Check pyTree conformity."""
    errors = []
    if level <= 0 or level == 0:
        # check version node
        errors += checkVersionNode(t, verbose=verbose)
    if level <= -1 or level == 1:
        # check nodes conformity
        errors += checkNodes(t, verbose=verbose)
    if level <= -2 or level == 2:
        # check unique base names
        errors += checkUniqueNames(t, 'CGNSBase_t', verbose=verbose)
    if level <= -3 or level == 3:
        # check unique zone names
        errors += checkUniqueNames(t, 'Zone_t', verbose=verbose)
    if level <= -4 or level == 4:
        # check unique BC names
        errors += checkUniqueNames(t, 'BC_t', verbose=verbose)
        # check unique BCMatch names
        errors += checkUniqueNames(t, 'GridConnectivity1to1_t', verbose=verbose)
        # check unique BCNearMatch/BCOverlap names
        errors += checkUniqueNames(t, 'GridConnectivity_t', verbose=verbose)
    if level <= -5 or level == 5:
        # check BC range
        errors += checkBCRanges(t, 'BC_t', verbose=verbose)
        # check BCMatch range
        errors += checkBCRanges(t, 'GridConnectivity1to1_t', verbose=verbose)
        # check BCMatch opposite range
        errors += checkDonorRanges(t, 'GridConnectivity1to1_t', verbose=verbose)
        # check BCNearMatch/Overlap range
        errors += checkBCRanges(t, 'GridConnectivity_t', verbose=verbose)
        # check BCNearMatch opposite range
        errors += checkDonorRanges(t, 'GridConnectivity_t', verbose=verbose)
    if level <= -6 or level == 6:
        # check BCMatch opposite range
        errors += checkOppositRanges(t, 'GridConnectivity1to1_t', verbose=verbose)
        # check BCNearMatch/Overlap opposite range
        errors += checkOppositRanges(t, 'GridConnectivity_t', verbose=verbose)
    if level <= -7 or level == 7:
        # check zone family
        errors += checkZoneFamily(t, verbose=verbose)
        # check BC family
        errors += checkBCFamily(t, verbose=verbose)
    if level <= -8 or level == 8:
        # check CGNS type for each node
        errors += checkCGNSType(t, verbose=verbose)
    if level <= -9 or level == 9:
        # check element nodes (connectivity)
        errors += checkElementNodes(t, verbose=verbose)
    if level <= -10 or level == 10:
        # check valid CGNS var name
        errors += checkCGNSVarNames(t, verbose=verbose)
    if level <= -11 or level == 11:
        # check Coordinates in fields
        #errors += checkCoordinatesInFields(t)
        # check field dimensions
        errors += checkFieldConformity(t, verbose=verbose)
        # check NAN or infinite in fields
        errors += checkNAN(t, verbose=verbose)
    if level <= -12 or level == 12:
        # check if some names are longer than 32 chars
        errors += checkNameLength(t, verbose=verbose)
    if level <= -13 or level == 13:
        errors += checkBaseZonesDim(t, verbose=verbose)
    # Returns only the node and the message in errors
    retErrors = []
    for i in range(len(errors)//3): retErrors += [errors[3*i], errors[3*i+2]]
    return retErrors

#==============================================================================
# Correct pyTree
#==============================================================================
def correctPyTree(t, level=-20, verbose=True):
    """Correct non conformities in tree."""
    tp = Internal.copyRef(t)
    _correctPyTree(tp, level, verbose)
    return tp

def _correctPyTree(t, level=-20, verbose=True):
    """Correct non conformities in tree."""
    # Corrects the version node
    if level <= 0 or level == 0:
        _correctVersionNode(t, verbose)
    # Removes non-conform nodes
    if level <= -1 or level == 1:
        _correctNodes(t, verbose)
    # Renames bases
    if level <= -2 or level == 2:
        _correctNames(t, 'CGNSBase_t', verbose)
    # Renames zones
    if level <= -3 or level == 3:
        _correctNames(t, 'Zone_t', verbose)
    # Renames BCs
    if level <= -4 or level == 4:
        _correctNames(t, 'BC_t', verbose)
        _correctNames(t, 'GridConnectivity1to1_t', verbose)
        _correctNames(t, 'GridConnectivity_t', verbose)
    # Removes BCs with invalid ranges
    if level <= -5 or level == 5:
        _correctBCRanges(t, 'BC_t', verbose)
        _correctBCRanges(t, 'GridConnectivity1to1_t', verbose)
        _correctDonorRanges(t, 'GridConnectivity1to1_t', verbose)
        _correctBCRanges(t, 'GridConnectivity_t', verbose)
        _correctDonorRanges(t, 'GridConnectivity_t', verbose)
    # Removes BCs with invalid opposite windows
    if level <= -6 or level == 6:
        _correctOppositRanges(t, 'GridConnectivity1to1_t', verbose)
        _correctOppositRanges(t, 'GridConnectivity_t', verbose)
    # Corrects forgotten families
    if level <= -7 or level == 7:
        _correctZoneFamily(t, verbose)
        _correctBCFamily(t, verbose)
    # Corrects nodes with wrong CGNS type
    if level <= -8 or level == 8:
        _correctCGNSType(t, verbose)
    # Corrects element nodes (connectivity)
    if level <= -9 or level == 9:
        _correctElementNodes(t, verbose)
    # Corrects non-CGNS variable names
    if level <= -10 or level == 10:
        _correctCGNSVarNames(t, verbose)
    # Correct field conformity and remove NANs in fields
    if level <= -11 or level == 11:
        #_correctCoordinatesInFields(t)
        _correctFieldConformity(t, verbose)
        _correctNAN(t, verbose)
    # Truncates names > 32 chars
    if level <= -12 or level == 12:
        _correctNameLength(t, verbose)
    # Corrects the base dimension
    if level <= -13 or level == 13:
        _correctBaseZonesDim(t, splitBases=True)
    C.registerAllNames(t)

    return None

#==============================================================================
# Check version node
# Must be first in the tree and not duplicated.
#==============================================================================
def checkVersionNode(t, verbose=True):
    """Check version node."""
    errors = []
    if len(t) == 4 and t[3] == 'CGNSTree_t':
        version = Internal.getNodesFromType1(t, 'CGNSLibraryVersion_t')
        if version == []:
            msg = 'Missing CGNS version node.'
            errors += [None, t, msg]
            if verbose: print(msg)
        elif t[2][0] != version[0]:
            msg = 'CGNS version node must be first in tree sons.'
            errors += [version[0], t, msg]
            if verbose: print(msg)
        if len(version) > 1:
            for v in version[1:]:
                msg = 'Only one CGNS version node is allowed.'
                errors += [v, t, msg]
                if verbose: print(msg)
    return errors

#==============================================================================
# Correct version node, creates one or removes extras
#==============================================================================
def _correctVersionNode(t, verbose=True):
    """Correct version node."""
    errors = checkVersionNode(t, verbose=verbose)
    le = len(errors)//3
    added = 0
    for e in range(le):
        node = errors[3*e]
        if node is None: t[2].insert(0, Internal.createCGNSVersionNode())
        else:
            c = 0
            for n in t[2]:
                if n[3] == 'CGNSLibraryVersion_t' and id(n) == id(node):
                    del t[2][c]; break
                c += 1
            if added == 0: t[2].insert(0, node); added = 1
    if le > 0 and verbose: print("Node corrected.")
    return None

#==============================================================================
# CheckNodes returns the list of non-conform nodes
# CheckNodes also modifies nodes having as value strings
# with spaces at the beginning or end
#==============================================================================
def checkNodes(node, verbose=True):
    """Check basic node conformity."""
    errors = []
    isStd = Internal.isStdNode(node)
    if isStd >= 0:
        for c in node[isStd:]: checkNode__(c, node, errors, verbose)
    else: checkNode__(node, node, errors, verbose)
    return errors

#==============================================================================
def checkNode__(node, parent, errors, verbose=True):
    """Check node conformity recursively."""
    sons = []
    # node must be a list
    if isinstance(node, list):
        # node must have length 4 [name, value, [children], type]
        if len(node) == 4:
            # if node[1] is a string -> strip
            if isinstance(node[1], str): node[1] = node[1].strip()
            if isinstance(node[1], numpy.ndarray) and (node[1].dtype.kind == 'S' or node[1].dtype.kind == 'a'):
                val = Internal.getValue(node)
                if isinstance(val, str):
                    val = val.strip()
                    Internal.setValue(node, val)

            # node[0] (name) is a string or None
            if not isinstance(node[0], str) and node[0] is None:
                msg = "Node[0] of node %s must be a string designing node name."%node[0]
                errors += [node, parent, msg]
                if verbose: print(msg)

            # node[2] (children list) must be a list
            if not isinstance(node[2], list):
                msg = "Node[2] of node %s must be a list of sons."%node[0]
                errors += [node, parent, msg]
                if verbose: print(msg)
            else: sons = node[2]

            # node[3] must be a string ending with _t ...
            if not isinstance(node[3], str):
                msg = "Node[3] of node %s must be a string designing the node type."%node[0]
                errors += [node, parent, msg]
                if verbose: print(msg)
            #if node[3][-2:] != '_t' and node[3] != "int[IndexDimension]":
            #    errors += [node, parent, "Node[3] of node %s must be a string designing the node type."%node[0]]

        else:
            msg = "Node %s has a length != 4."%node[0]
            errors += [node, parent, msg]
            if verbose: print(msg)
    else:
        msg = "Node is not a list."
        errors += [node, parent, msg]
        if verbose: print(msg)

    for n in sons: checkNode__(n, node, errors, verbose)

#==============================================================================
# Deletes non-conform nodes
#==============================================================================
def _correctNodes(t, verbose=True):
    """Delete non conform nodes."""
    errors = checkNodes(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        c = Internal.getNodePosition(node, parent)
        del parent[2][c]
    if le > 0 and verbose: print("Nodes deleted.")
    return None

#==============================================================================
# Check name length
# Check if node[0] has less than 32 chars (legacy constraint for cgnsview)
#==============================================================================
def checkNameLength(node, verbose=True):
    """Check node[0] length. Must be < 32 chars."""
    errors = []
    isStd = Internal.isStdNode(node)
    if isStd >= 0:
        for c in node[isStd:]: checkNameLength__(c, node, errors, verbose)
    else: checkNameLength__(node, node, errors, verbose)
    return errors

#==============================================================================
def checkNameLength__(node, parent, errors, verbose=True):
    sons = []
    if len(node[0]) > 32:
        msg = "Node name %s has a length > 32."%node[0]
        errors += [node, parent, msg]
        if verbose: print(msg)
    for n in sons: checkNameLength__(n, node, errors, verbose)

#==============================================================================
# Truncate > 32 node names
#==============================================================================
def _correctNameLength(t, verbose=True):
    """Truncate node names if necessary."""
    errors = checkNameLength(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        name = node[0]
        if node[3] == 'Zone_t':
            newName = name[0:31]
            newName = C.getZoneName(newName)
            if len(newName) > 32: newName = newName[0:32]
            node[0] = newName
            Internal._renameNode(t, name, newName)
        elif node[3] == 'BC_t':
            newName = name[0:31]
            newName = C.getBCName(newName)
            if len(newName) > 32: newName = newName[0:32]
            node[0] = newName
            Internal._renameNode(t, name, newName)
        elif node[3] == 'CGNSBase_t':
            newName = name[0:31]
            newName = C.getBaseName(newName)
            if len(newName) > 32: newName = newName[0:32]
            node[0] = newName
            Internal._renameNode(t, name, newName)
        else:
            node[0] = name[0:32]

        if verbose: print("Replacing %s with %s."%(name, node[0]))
    return None

#==============================================================================
# Verifies that node names of given type are unique
# Optimized for Base, Zone, BC and GC
#==============================================================================
def checkUniqueNames(t, ntype, verbose=True):
    """Verify unique names for given node type."""
    nameServer = {}
    errors = []

    if ntype == 'CGNSBase_t':
        nodes = Internal.getBases(t)
        for n in nodes:
            name = n[0]
            if name not in nameServer: nameServer[name] = 0
            else:
                msg = "Base name %s is already used."%n[0]
                errors += [n, t, msg]
                if verbose: print(msg)

    elif ntype == 'Zone_t':
        bases = Internal.getBases(t)
        for b in bases:
            nodes = Internal.getNodesFromType1(b, 'Zone_t')
            for n in nodes:
                name = n[0]
                if name not in nameServer: nameServer[name] = 0
                else:
                    msg = "Zone name %s is already used."%n[0]
                    errors += [n, b, msg]
                    if verbose: print(msg)

    elif ntype == 'BC_t':
        zones = Internal.getZones(t)
        for z in zones:
            zbcs = Internal.getNodesFromType1(z, 'ZoneBC_t')
            for zbc in zbcs:
                nodes = Internal.getNodesFromType1(zbc, 'BC_t')
                for n in nodes:
                    name = n[0]
                    if name not in nameServer: nameServer[name] = 0
                    else:
                        msg = "BC name %s (zone %s) is already used."%(n[0],z[0])
                        errors += [n, zbc, msg]
                        if verbose: print(msg)

    elif ntype == 'GridConnectivity_1to1_t':
        zones = Internal.getZones(t)
        for z in zones:
            gcs = Internal.getNodesFromType1(z, 'ZoneGridConnectivity_t')
            for gc in gcs:
                nodes = Internal.getNodesFromType1(gc, 'GridConnectivity_1to1_t')
                for n in nodes:
                    name = n[0]
                    if name not in nameServer: nameServer[name] = 0
                    else:
                        msg = "BCMatch name %s (zone %s) is already used."%(n[0],z[0])
                        errors += [n, gc, msg]
                        if verbose: print(msg)

    elif ntype == 'GridConnectivity_t':
        zones = Internal.getZones(t)
        for z in zones:
            gcs = Internal.getNodesFromType1(z, 'ZoneGridConnectivity_t')
            for gc in gcs:
                nodes = Internal.getNodesFromType1(gc, 'GridConnectivity_t')
                for n in nodes:
                    name = n[0]
                    if name not in nameServer: nameServer[name] = 0
                    else:
                        msg = "GridConnectivity name %s (zone %s) is already used."%(n[0],z[0])
                        errors += [n, gc, msg]
                        if verbose: print(msg)
    else:
        nodes = Internal.getNodesFromType(t, ntype)
        for n in nodes:
            name = n[0]
            if name not in nameServer: nameServer[name] = 0
            else:
                (p,c) = Internal.getParentOfNode(t, n)
                msg = "Node name %s is already used."%n[0]
                errors += [n, p, msg]
                if verbose: print(msg)
    return errors

#==============================================================================
# Change node name if already defined
#==============================================================================
def _correctNames(t, ntype, verbose=True):
    """Rename nodes with non-unique names by appending an index."""
    nameServer = {}
    if ntype == 'CGNSBase_t': nodes = Internal.getBases(t)
    elif ntype == 'Zone_t': nodes = Internal.getZones(t)
    else: nodes = Internal.getNodesFromType(t, ntype)
    zoneDonors = []
    for n in nodes:
        name = n[0]
        if name not in nameServer: nameServer[name] = 0
        else: # already existing
            c = nameServer[name]; ret = 1
            while ret == 1:
                name2 = '%s.%d'%(name,c)
                if name2 not in nameServer: ret = 0
                else: ret = 1
                c += 1
            nameServer[name2] = 0
            nameServer[name] = c
            if n[3] == 'Zone_t': zoneDonors.append((n[0], name2))
            n[0] = name2

    # Modifies zoneDonors
    _correctDonors(t, 'GridConnectivity1to1_t', zoneDonors)
    _correctDonors(t, 'GridConnectivity_t', zoneDonors)

    # Modifies the attachments
    return None

#==============================================================================
# Corrects occurrences of a zone name in BCs
def _correctDonors(t, ntype, zoneDonors):
    """Update donor zone names in connectivity nodes."""
    zones = Internal.getZones(t)
    for z in zones:
        nodes = Internal.getNodesFromType2(z, ntype)
        for n in nodes:
            zdonorname = Internal.getValue(n)
            for zd in zoneDonors:
                if zd[0] == zdonorname: Internal._setValue(n, zd[1])
    return None

#==============================================================================
# Check BC ranges
# IN: t: tree to check
# IN: ntype: type of BC node to check (BC_t,...)
# Verifies that the BC range is contained in the grid
# Verifies that the BC faces are contained in the grid
# Verifies that the window is not volumetric
# Corrects the shape of ranges if it's in C order
#==============================================================================
def checkBCRanges(t, ntype, verbose=True):
    """Check BC range validity for structured zones."""
    errors = []
    if ntype == 'BC_t': ctype = 'ZoneBC_t'
    else: ctype = 'ZoneGridConnectivity_t'
    zones = Internal.getZones(t)
    for z in zones:
        dim = Internal.getZoneDim(z)
        if dim[0] != 'Structured': continue  # no check in unstructured
        bcs = Internal.getNodesFromType1(z, ctype)
        for bc in bcs:
            nodes = Internal.getNodesFromType1(bc, ntype)
            for n in nodes:
                prange = Internal.getNodesFromName1(n, 'PointRange')
                for r in prange:
                    if r[1].shape == (2,3):
                        r[1] = numpy.reshape(r[1], (3,2), order='F')
                    if r[1].shape == (3,2):
                        win = Internal.range2Window(r[1])
                    else: win = None # no check in unstructured
                    # Check structured only for now
                    error = 0
                    if win is not None:
                        # Volumetric window
                        if win[0] != win[1] and win[2] != win[3] and win[4] != win[5]: error = 1
                        # imin out of bounds
                        if win[0] < 0 or win[0] > dim[1]: error = 1
                        # imax out of bounds
                        if win[1] < 0 or win[1] > dim[1]: error = 1
                        # jmin out of bounds
                        if win[2] < 0 or win[2] > dim[2]: error = 1
                        # jmax out of bounds
                        if win[3] < 0 or win[3] > dim[2]: error = 1
                        # kmin out of bounds
                        if win[4] < 0 or win[4] > dim[3]: error = 1
                        # kmax out of bounds
                        if win[5] < 0 or win[5] > dim[3]: error = 1

                    if error == 1:
                        msg = "Range of BC %s is invalid for zone %s."%(n[0],z[0])
                        errors += [n, bc, msg]
                        if verbose: print(msg)
    return errors

def checkBCFaces(t, ntype, verbose=True):
    """Verify BC faces are contained in zone elements."""
    errors = []
    if ntype == 'BC_t': ctype = 'ZoneBC_t'
    else: ctype = 'ZoneGridConnectivity_t'
    zones = Internal.getZones(t)
    for z in zones:
        bcs = Internal.getNodesFromType1(z, ctype)
        for bc in bcs:
            r = Internal.getElementRange(bc, type="NGON")
            if r is not None: nfaces = r[1]-r[0]+1
            else: nfaces = 0
            nodes = Internal.getNodesFromType2(z, ntype)
            for n in nodes:
                plist = Internal.getNodesFromName1(n, 'PointList')
                for r in plist:
                    faces = r[1]
                    faces1 = faces[faces > nfaces]
                    faces2 = faces[faces < 1]
                    if faces1.size > 0 or faces2.size > 0:
                        msg = "Faces of BC %s is invalid for zone %s."%(n[0],z[0])
                        errors += [n, bc, msg]
                        if verbose: print(msg)
    return errors

#==============================================================================
# Check donor BC ranges
# IN: t: tree to check
# IN: ntype: type of BC node to check (BC_t,...)
# Verifies that the donor range is contained in the donor grid
#==============================================================================
def checkDonorRanges(t, ntype, verbose=True):
    """Check donor BC range validity for structured zones."""
    errors = []
    if ntype == 'BC_t': ctype = 'ZoneBC_t'
    else: ctype = 'ZoneGridConnectivity_t'
    zones = Internal.getZones(t)
    for z in zones:
        bcs = Internal.getNodesFromType1(z, ctype)
        for bc in bcs:
            nodes = Internal.getNodesFromType1(bc, ntype)
            for n in nodes:
                donorName = Internal.getValue(n)
                donors = Internal.getNodesFromName2(t, donorName)
                if donors != []:
                    if all([Internal.getType(d) == 'Zone_t' for d in donors]):
                        dim = Internal.getZoneDim(donors[0])
                        if dim[0] != 'Structured': continue  # no check in unstructured
                        r = Internal.getElementRange(donors[0], type="NGON")
                        if r is not None: nfaces = r[1]-r[0]+1
                        else: nfaces = 0
                        prange = Internal.getNodesFromName1(n, 'PointRangeDonor')
                        for r in prange:
                            if r[1].shape == (2,3):
                                r[1] = numpy.reshape(r[1], (3,2), order='F')
                            if r[1].shape == (3,2):
                                win = Internal.range2Window(r[1])
                            else: win = [0,0,0,0,0,0] # no check in unstructured
                            error = 0
                            if win[0] != win[1] and win[2] != win[3] and win[4] != win[5]: error = 1
                            if win[0] < 0 or win[0] > dim[1]: error = 1
                            if win[1] < 0 or win[1] > dim[1]: error = 1
                            if win[2] < 0 or win[2] > dim[2]: error = 1
                            if win[3] < 0 or win[3] > dim[2]: error = 1
                            if win[4] < 0 or win[4] > dim[3]: error = 1
                            if win[5] < 0 or win[5] > dim[3]: error = 1

                            if error == 1:
                                msg = "Range of donor BC %s is invalid for zone %s."%(n[0],z[0])
                                errors += [n, bc, msg]
                                if verbose: print(msg)

                    elif all([Internal.getType(d) == 'Family_t' for d in donors]):
                        if not all([Internal.getName(d) == donorName for d in donors]):
                            msg = "Type donor %s %s is invalid for zone %s."%(ntype,n[0],z[0])
                            errors += [n, bc, msg]
                            if verbose: print(msg)
                    else:
                        msg = "Type donor %s %s is invalid for zone %s."%(ntype,n[0],z[0])
                        errors += [n, bc, msg]
                        if verbose: print(msg)
    return errors

def checkDonorFaces(t, ntype, verbose=True):
    """Verify donor BC faces are contained in zone elements."""
    errors = []
    if ntype == 'BC_t': ctype = 'ZoneBC_t'
    else: ctype = 'ZoneGridConnectivity_t'
    zones = Internal.getZones(t)
    for z in zones:
        bcs = Internal.getNodesFromType1(z, ctype)
        for bc in bcs:
            r = Internal.getElementRange(bc, type="NGON")
            if r is not None: nfaces = r[1]-r[0]+1
            else: nfaces = 0
            nodes = Internal.getNodesFromType1(bc, ntype)
            for n in nodes:
                donorName = Internal.getValue(n)
                donors = Internal.getNodesFromName2(t, donorName)
                if donors != []:
                    plist = Internal.getNodesFromName1(n, 'PointListDonor')
                    for r in plist:
                        faces = r[1]
                        faces1 = faces[faces > nfaces]
                        faces2 = faces[faces < 1]
                        if faces1.size > 0 or faces2.size > 0:
                            msg = "Faces of donor BC %s is invalid for zone %s."%(n[0],z[0])
                            errors += [n, bc, msg]
                            if verbose: print(msg)
    return errors

#==============================================================================
# Removes BCs of given type with invalid ranges
#==============================================================================
def _correctBCRanges(t, ntype, verbose=True):
    """Remove BC nodes with invalid ranges."""
    errors = checkBCRanges(t, ntype, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        c = Internal.getNodePosition(node, parent)
        del parent[2][c]
    if le and verbose: print("Non conform BCs removed.")
    return None

#==============================================================================
# Removes BCs with invalid donor ranges
#==============================================================================
def _correctDonorRanges(t, ntype, verbose=True):
    """Remove BC donor nodes with invalid ranges."""
    errors = checkDonorRanges(t, ntype, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        c = Internal.getNodePosition(node, parent)
        del parent[2][c]
    if le and verbose: print("Non conform BCs removed.")
    return None

#==============================================================================
# modify PointRange min/max into max/min for 1to1 GC if Transform index
# is negative - to be compliant by the standard (connectMatch always do min/max)
#==============================================================================
def _reorderBCMatchPointRange(t):
    """Reorder BCMatch PointRange min/max for negative Transform indices."""
    for z in Internal.getZones(t):
        for gc in Internal.getNodesFromType2(z, 'GridConnectivity1to1_t'):
            TR = Internal.getNodeFromName1(gc, 'Transform')
            TR = Internal.getValue(TR)
            trirac1 = TR[0]; trirac2 = TR[1]; trirac3 = TR[2]
            PRN = Internal.getNodeFromName1(gc, 'PointRangeDonor')
            win = Internal.range2Window(Internal.getValue(PRN))
            [imin, imax, jmin, jmax, kmin, kmax] = win
            if imin != imax and trirac1<0:
                win[0] = imax; win[1] = imin
            if jmin != jmax and trirac2<0:
                win[2] = jmax; win[3] = jmin
            if kmin != kmax and trirac3<0:
                win[4] = kmax; win[5] = kmin
            PR = Internal.window2Range(win)
            PRN[1] = PR
    return None

#==============================================================================
# Verifies opposite window ranges
# The donor must exist and ranges must be coherent
# IN: ntype: GridConnectivity1to1_t or GridConnectivity_t
#==============================================================================
def checkOppositRanges(t, ntype, verbose=True):
    """Verify opposite window ranges for BCMatch and BCNearMatch nodes."""
    errors = []
    delta = numpy.empty(3, Internal.E_NpyInt); deltaopp = numpy.empty(3, Internal.E_NpyInt)
    zones = Internal.getZones(t)
    for z in zones:
        zname = z[0]
        bcs = Internal.getNodesFromType1(z, 'ZoneGridConnectivity_t')
        for bc in bcs:
            nodes = Internal.getNodesFromType1(bc, ntype)
            dimZone = Internal.getZoneDim(z)[4]
            for n in nodes:
                prange = Internal.getNodesFromName1(n, 'PointRange')
                prangedonor = Internal.getNodesFromName2(n, 'PointRangeDonor')#NearMatch: necessary to go to level 2
                mtype = Internal.getNodeFromName1(n, 'GridConnectivityType')
                if mtype is not None: mtype = Internal.getValue(mtype)
                else: mtype = 'Match'
                zdonorname = Internal.getValue(n)
                zdonor = Internal.getNodesFromName2(t, zdonorname)
                if zdonor == []:
                    msg = "Donor zone %s of BC %s (zone %s) does not exist."%(zdonorname,n[0],z[0])
                    errors += [n, bc, msg]
                    if verbose: print(msg)
                else:
                    if mtype != 'Overset' and prange != [] and prangedonor != []:
                        for z in zdonor:
                            if z[3] == 'Zone_t': zdonor = z; break
                        # Verifies that the donor is in the same base (too expensive)
                        #(b1, c1) = Internal.getParentOfNode(t, z)
                        #(b2, c2) = Internal.getParentOfNode(t, zdonor)
                        #if (b1[0] != b2[0] and mtype == 'Match'):
                        #    errors += [n, "Donor zone %s of BC %s (zone %s) is not in the same base as zone %s."%(zdonorname,n[0],z[0],z[0])]
                        #else:
                        # Verifies that the pair (prange,prangedonor) exists in the donor zone
                        nodesopp = Internal.getNodesFromType2(zdonor, ntype)
                        dim = Internal.getZoneDim(zdonor)
                        error = 1
                        for nopp in nodesopp:
                            if n is not nopp:
                                prangeopp = Internal.getNodesFromName1(nopp, 'PointRange')
                                prangedonoropp = Internal.getNodesFromName2(nopp, 'PointRangeDonor') # NearMatch: necessary to go to level 2
                                mtypeopp = Internal.getNodeFromName1(nopp, 'GridConnectivityType')
                                if mtypeopp is not None: mtypeopp = Internal.getValue(mtypeopp)
                                else: mtypeopp = 'Match'
                                zoppdonorname = Internal.getValue(nopp)
                                if zoppdonorname == zname and mtype == mtypeopp:
                                    # current zone
                                    rangez = Internal.range2Window(prange[0][1])
                                    rangezd = Internal.range2Window(prangedonor[0][1])
                                    # donor zone
                                    rangezopp = Internal.range2Window(prangeopp[0][1])
                                    rangezoppd = Internal.range2Window(prangedonoropp[0][1])
                                    if rangez == rangezoppd and rangezd == rangezopp: error = 0
                        if error == 1:
                            msg = "Opposite window from zone %s of BC %s (zone %s) does not exist."%(zdonorname,n[0],zname)
                            errors += [n, bc, msg]
                            if verbose: print(msg)
                        # Check of ranges
                        for ropp in prangedonor:
                            if ropp[1].shape == (2,3):
                                ropp[1] = numpy.reshape(ropp[1], (3,2), order='F')
                            if ropp[1].shape == (3,2):
                                winopp = Internal.range2Window(ropp[1])
                            else: winopp = [-1,0,0,0,0,0]
                            error = 0
                            if winopp[0] != winopp[1] and winopp[2] != winopp[3] and winopp[4] != winopp[5]: error = 1
                            if winopp[0] < 0 or winopp[0] > dim[1]: error = 1
                            if winopp[1] < 0 or winopp[1] > dim[1]: error = 1
                            if winopp[2] < 0 or winopp[2] > dim[2]: error = 1
                            if winopp[3] < 0 or winopp[3] > dim[2]: error = 1
                            if winopp[4] < 0 or winopp[4] > dim[3]: error = 1
                            if winopp[5] < 0 or winopp[5] > dim[3]: error = 1
                            if error == 1:
                                msg = "Donor range of BC %s is invalid for zone %s."%(n[0],z[0])
                                errors += [n, bc, msg]
                                if verbose: print(msg)
                            else:
                                if ntype == 'GridConnectivity1to1_t': # BCMatch only
                                    # check consistency of current and donor windows in each direction, taking into account Transform
                                    transform = Internal.getNodesFromName1(n, 'Transform')
                                    for r in prange:
                                        if r[1].shape == (2,3):
                                            r[1] = numpy.reshape(r[1], (3,2), order='F')
                                        if r[1].shape == (3,2):
                                            win = Internal.range2Window(r[1])
                                        else: win = [0,0,0,0,0,0]
                                        if transform != []: # not mandatory, [+1,+2,+3] by default.
                                            transform = transform[0][1]
                                        else:
                                            transform = numpy.empty(3, Internal.E_NpyInt)
                                            transform[0] = 1; transform[1] = 2; transform[2] = 3
                                        delta[0] = abs(win[1] - win[0]) # delta i for win
                                        if dimZone > 1: delta[1] = abs(win[3] - win[2]) # delta j for win
                                        if dimZone == 3: delta[2] = abs(win[5] - win[4]) # delta k for win
                                        deltaopp[0] = abs(winopp[1] - winopp[0]) # delta i for winopp
                                        if dimZone > 1: deltaopp[1] = abs(winopp[3] - winopp[2]) # delta j for winopp
                                        if dimZone == 3: deltaopp[2] = abs(winopp[5] - winopp[4]) # delta k for winopp
                                        if dimZone == 3:
                                            if ((delta[0] != deltaopp[abs(transform[0])-1]) or
                                                (delta[1] != deltaopp[abs(transform[1])-1]) or
                                                    (delta[2] != deltaopp[abs(transform[2])-1])):
                                                msg = "window of BC %s for zone %s does not match with its opposite window."%(n[0],z[0])
                                                errors += [n, bc, msg]
                                                if verbose: print(msg)
                                        elif dimZone == 2:
                                            if ((delta[0] != deltaopp[abs(transform[0])-1]) or
                                                    (delta[1] != deltaopp[abs(transform[1])-1])):
                                                msg = "window of BC %s for zone %s does not match with its opposite window."%(n[0],z[0])
                                                errors += [n, bc, msg]
                                                if verbose: print(msg)

                                        elif dimZone == 1:
                                            if delta[0] != deltaopp[abs(transform[0])-1]:
                                                msg = "window of BC %s for zone %s does not match with its opposite window."%(n[0],z[0])
                                                errors += [n, bc, msg]
                                                if verbose: print(msg)
    return errors

#==============================================================================
# Removes GCs that don't have an existing donor
#                that have incoherent ranges
#                whose donor doesn't have the reciprocal node
#==============================================================================
def _correctOppositRanges(t, ntype, verbose=True):
    """Remove GC nodes without valid opposite donors or coherent ranges."""
    errors = checkOppositRanges(t, ntype, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        c = Internal.getNodePosition(node, parent)
        del parent[2][c]
    if le and verbose: print("Non conform GCs remmoved.")
    return None

#==============================================================================
# If a zone is tagged with a family, the family must be declared
# in its base
#==============================================================================
def checkZoneFamily(t, verbose=True):
    errors = []
    bases = Internal.getBases(t)
    for b in bases:
        zones = Internal.getZones(b)
        for z in zones:
            fs = Internal.getNodesFromType1(z, 'FamilyName_t')
            fs += Internal.getNodesFromType1(z, 'AdditionalFamilyName_t')
            for f in fs: # tagged zone
                name = Internal.getValue(f)
                # Check for family
                ref = Internal.getNodeFromName1(b, name)
                if ref is None:
                    msg = 'FamilyZone %s (referenced by zone %s) is not defined in base.'%(name,z[0])
                    errors += [b, t, msg]
                    if verbose: print(msg)
                elif ref[3] != 'Family_t':
                    msg = 'FamilyZone %s (referenced by zone %s) is not defined in base.'%(name,z[0])
                    errors += [b, t, msg]
                    if verbose: print(msg)
    return errors

#==============================================================================
# If a family is not declared, we add it to the base
#==============================================================================
def _correctZoneFamily(t, verbose=True):
    errors = checkZoneFamily(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        name = errors[3*e+2]
        name = name.split(' '); name = name[1]
        C._addFamily2Base(node, name)
    if le > 0 and verbose: print("Families added to base.")
    return None

#==============================================================================
# If a zone uses a familyBC, the family must be declared
# in its base
#==============================================================================
def checkBCFamily(t, verbose=True):
    errors = []
    bases = Internal.getBases(t)
    for base in bases:
        zones = Internal.getZones(base)
        for z in zones:
            BCs = Internal.getNodesFromType2(z, 'BC_t')
            for b in BCs:
                f = Internal.getNodeFromType1(b, 'FamilyName_t')
                if f is not None: # zone with BC family
                    name = Internal.getValue(f)
                    # Check for family
                    refs = Internal.getNodesFromName1(base, name)
                    for ref in refs:
                        if ref[3] != 'Family_t': refs.remove(ref)
                    if refs == []:
                        msg = 'FamilyBC %s (referenced by zone %s) is not defined in base.'%(name,z[0])
                        errors += [base, t, msg]
                        if verbose: print(msg)
                    elif refs[0][3] != 'Family_t':
                        msg = 'FamilyBC %s (referenced by zone %s) is not defined in base.'%(name,z[0])
                        errors += [base, t, msg]
                        if verbose: print(msg)
    return errors

#==============================================================================
# If a BC family is not declared, we add it to the base
#==============================================================================
def _correctBCFamily(t, verbose=True):
    errors = checkBCFamily(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        name = errors[3*e+2]
        name = name.split(' '); name = name[1]
        C._addFamily2Base(node, name, bndType='UserDefined')
    if le > 0 and verbose: print("Families added to base.")
    return None

#==============================================================================
# Verifies that in a base, all zones have the same cellDim as the base
#==============================================================================
def checkBaseZonesDim(t, verbose=True):
    errors = []
    bases = Internal.getBases(t)
    for b in bases:
        dimBase = b[1][0]
        zones = Internal.getNodesFromType1(b, 'Zone_t')
        for z in zones:
            dim = Internal.getZoneDim(z)
            if dim[4] != dimBase:
                msg = "Zone %s cellDim (%d) is inconsistent with base %s cellDim (%d)."%(z[0],dim[4],b[0],dimBase)
                errors += [b, b, msg]
                if verbose: print(msg)
    return errors

#==============================================================================
# Update all bases with the max dim found in their zones
# if splitBases: enforce bases to have homogenous cellDims by splitting base
#==============================================================================
def _correctBaseZonesDim(t, splitBases=False):
    """Correct base dimensions and optionally split bases."""
    bases = Internal.getBases(t)
    if len(bases) == 0: return None
    for b in bases:
        zones = Internal.getZones(b)
        z1 = []; z2 = []; z3 = [] # zones of dim 1,2,3
        listOfAddBases = []
        listOfRmBases = []
        for z in zones:
            try:
                dim = Internal.getZoneDim(z)
                if dim[4] <= 1: z1.append(z)
                elif dim[4] == 2: z2.append(z)
                elif dim[4] == 3: z3.append(z)
            except: pass
        lz1 = len(z1); lz2 = len(z2); lz3 = len(z3)
        lzmax = max(lz1, lz2, lz3)
        # put max dim in base node
        if lz3 > 0: b[1][0] = 3
        elif lz2 > 0: b[1][0] = 2
        elif lz1 > 0: b[1][0] = 1
        else: pass

        if lz1+lz2+lz3 > lzmax and splitBases:
            listOfRmBases.append(b[0])
            if lz1 != 0:
                listOfAddBases.append([1, b[0]+'.1', z1])
            if lz2 != 0:
                listOfAddBases.append([2, b[0]+'.2', z2])
            if lz3 != 0:
                listOfAddBases.append([3, b[0]+'.3', z3])

    if splitBases:
        for baseName in listOfRmBases:
            Internal._rmNodeByPath(t, baseName)

        for b in listOfAddBases:
            cellDim, baseName, zones = b
            base = Internal.newCGNSBase(baseName, cellDim=cellDim, physDim=3, parent=t)
            base[2] += Internal.getZones(zones)

    return None

#===============================================================================
# check if the PointRanges for a zone z (ZoneBC or ZoneGridConnectivity) are
# compatible with multigrid
#===============================================================================
def checkMGForBCRanges(z, ntype, multigrid, sizemin, verbose=True):
    puiss = 2**(multigrid)
    errors = []
    nodes = Internal.getNodesFromType2(z, ntype)
    for n in nodes:
        PRS = Internal.getNodesFromName1(n, 'PointRange')
        for PR in PRS:
            [imin,imax,jmin,jmax,kmin,kmax] = Internal.range2Window(PR[1])
            if imin != imax:
                di = (imax-imin)
                res = (di+1)/puiss
                if di%puiss != 0:
                    msg = "BC %s of zone %s is not multigrid of level %d in direction i."%(n[0],z[0],multigrid)
                    errors += [n,msg]
                    if verbose: print(msg)
                elif res < sizemin:
                    msg = "PointRange for BC %s of zone %s: not enough points on coarse grid in direction i."%(n[0],z[0])
                    errors += [n,msg]
                    if verbose: print(msg)
            if jmin != jmax:
                dj = (jmax-jmin)
                res = (dj+1)/puiss
                if dj%puiss != 0:
                    msg = "BC %s of zone %s is not multigrid of level %d in direction j."%(n[0],z[0],multigrid)
                    errors += [n,msg]
                    if verbose: print(msg)
                elif res < sizemin:
                    msg = "PointRange for BC %s of zone %s: not enough points on coarse grid in direction j."%(n[0],z[0])
                    errors += [n,msg]
                    if verbose: print(msg)
            if kmin != kmax:
                dk = (kmax-kmin)
                res = (dk+1)/puiss
                if dk%puiss != 0:
                    msg = "BC %s of zone %s is not multigrid of level %d in direction k."%(n[0],z[0],multigrid)
                    errors += [n,msg]
                    if verbose: print(msg)
                elif res < sizemin:
                    msg = "PointRange for BC %s of zone %s: not enough points on coarse grid in direction k."%(n[0],z[0])
                    errors+=[n,msg]
                    if verbose: print(msg)
    return errors

#===============================================================================
# check if the PointRangeDonor for a zone z (ZoneBC or ZoneGridConnectivity)
# are compatible with multigrid
#===============================================================================
def checkMGForDonorBCRanges(z, ntype, multigrid, sizemin, verbose=True):
    puiss = 2**(multigrid)
    errors = []
    nodes = Internal.getNodesFromType2(z, ntype)
    for n in nodes:
        PRS = Internal.getNodesFromName1(n, 'PointRangeDonor')
        for PR in PRS:
            [imin,imax,jmin,jmax,kmin,kmax] = Internal.range2Window(PR[1])
            if imin != imax:
                di = (imax-imin)
                res = (di+1)/puiss
                if di%puiss != 0:
                    msg = "PointRangeDonor for GC %s of zone %s is not multigrid of level %d in direction i."%(n[0],z[0],multigrid)
                    errors += [n,msg]
                    if verbose: print(msg)
                elif res < sizemin:
                    msg = "PointRangeDonor for GC %s of zone %s: not enough points on coarse grid in direction i."%(n[0],z[0])
                    errors += [n,msg]
                    if verbose: print(msg)
            if jmin != jmax:
                dj = (jmax-jmin)
                res = (dj+1)/puiss
                if dj%puiss != 0:
                    msg = "PointRangeDonor for GC %s of zone %s is not multigrid of level %d in direction j."%(n[0],z[0],multigrid)
                    errors += [n,msg]
                    if verbose: print(msg)
                elif res < sizemin:
                    msg = "PointRangeDonor for GC %s of zone %s: not enough points on coarse grid in direction j."%(n[0],z[0])
                    errors += [n,msg]
                    if verbose: print(msg)
            if kmin != kmax:
                dk = (kmax-kmin)
                res = (dk+1)/puiss
                if dk%puiss != 0:
                    msg = "PointRangeDonor for GC %s of zone %s is not multigrid of level %d in direction k."%(n[0],z[0],multigrid)
                    errors += [n,msg]
                    if verbose: print(msg)
                elif res < sizemin:
                    msg = "PointRangeDonor for GC %s of zone %s: not enough points on coarse grid in direction i."%(n[0],z[0])
                    errors += [n,msg]
                    if verbose: print(msg)
    return errors

#==============================================================================
# check if the tree is compatible with multigrid (zones, BC and connectivities)
# level is the MG level that must be ensured: N = 2^level+1
#==============================================================================
def checkMultigrid(t, level=1, nbMinCoarseB=5, nbMinCoarseW=3, verbose=True):
    """Check multigrid validity (zones, BC and connectivities)."""
    errors = []
    if level == 0: return errors
    puiss = 2**(level)

    for z in Internal.getZones(t):
        # check Dims
        dims = Internal.getZoneDim(z)
        if dims[0] == 'Structured':
            ni = dims[1]; nj = dims[2]; nk = dims[3]
            res = (ni-1)/puiss
            if (ni-1)%puiss != 0:
                msg = "Zone %s is not multigrid of level %d in direction i."%(z[0],level)
                errors += [z,msg]
                if verbose: print(msg)
            elif res < nbMinCoarseB:
                msg = "Zone %s: not enough points on coarse grid for level %d in direction i."%(z[0],level)
                errors += [z,msg]
                if verbose: print(msg)
            res = (nj-1)/puiss
            if (nj-1)%puiss != 0:
                msg = "Zone %s is not multigrid of level %d in direction j."%(z[0],level)
                errors += [z,msg]
                if verbose: print(msg)
            elif res < nbMinCoarseB:
                msg = "Zone %s: not enough points on coarse grid for level %d in direction j."%(z[0],level)
                errors += [z,msg]
                if verbose: print(msg)
            res = (nk-1)/puiss
            if (nk-1)%puiss != 0:
                msg = "Zone %s is not multigrid of level %d in direction k."%(z[0],level)
                errors += [z,msg]
                if verbose: print(msg)
            elif res < nbMinCoarseB:
                msg = "Zone %s: not enough points on coarse grid for level %d in direction k."%(z[0],level)
                errors += [z,msg]
                if verbose: print(msg)

            # check BC ranges (receptors)
            errors += checkMGForBCRanges(z, 'BC_t', level, nbMinCoarseW, verbose)
            errors += checkMGForBCRanges(z, 'GridConnectivity1to1_t', level, nbMinCoarseW, verbose)
            errors += checkMGForBCRanges(z, 'GridConnectivity_t', level, nbMinCoarseW, verbose)
            # check BC ranges (donors)
            errors += checkMGForDonorBCRanges(z, 'GridConnectivity1to1_t', level,nbMinCoarseW, verbose)
            errors += checkMGForDonorBCRanges(z, 'GridConnectivity_t', level,nbMinCoarseW, verbose)
    return errors

#=============================================================================
# Check if the number of points of a zone does not exceed sizeMax
#=============================================================================
def checkSize(t, sizeMax=100000000, verbose=True):
    """Check if the number of points of zones dont exceed sizeMax."""
    errors = []
    for z in Internal.getZones(t):
        dims = Internal.getZoneDim(z)
        if dims[0] == 'Structured':
            npts = dims[1]*dims[2]*dims[3]
        else: npts = dims[1]
        if npts > sizeMax:
            msg = "Zone %s exceeds the maximum number of points (Npts=%d)."%(z[0],npts)
            errors += [z,msg]
            if verbose: print(msg)
    return errors

#==============================================================================
# Verifies that the node type is in CGNSTypes
#==============================================================================
def checkCGNSType(node, verbose=True):
    """Check if all node are of a valid CGNS type."""
    errors = []
    isStd = Internal.isStdNode(node)
    if isStd >= 0:
        for c in node[isStd:]: checkCGNSType__(c, node, errors, verbose)
    else: checkCGNSType__(node, node, errors, verbose)
    return errors

def checkCGNSType__(node, parent, errors, verbose=True):
    """Check if node type is valid recursively."""
    ntype = node[3]
    if ntype not in CGNSTypes:
        msg = 'Unknown CGNS type %s for node %s.\n'%(ntype, node[0])
        errors += [node, parent, msg]
        if verbose: print(msg)
    sons = node[2]
    for n in sons: checkCGNSType__(n, node, errors, verbose)

#==============================================================================
# Deletes nodes of invalid CGNS types
#==============================================================================
def _correctCGNSType(t, verbose=True):
    """Delete nodes of invalid CGNS types."""
    errors = checkCGNSType(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        c = Internal.getNodePosition(node, parent)
        del parent[2][c]
    if le > 0 and verbose: print("Invalid nodes deleted.")
    return None

#==============================================================================
# Check element nodes in t
# Verifies:
# if a zone has NGON+PE and no NFace
# referenced vertices exist for element and ngon
# no negative faces
#==============================================================================
def checkElementNodes(t, verbose=True):
    """Check element nodes recursively."""
    errors = []
    bases = Internal.getBases(t)
    for b in bases:
        zones = Internal.getZones(b)
        for z in zones:
            connects = Internal.getElementNodes(z)
            iBEs = []; iNGons = []; iNFaces = []; i = 0
            for c in connects:
                ctype = c[1][0]
                if ctype == 22: iNGons.append(i)
                elif ctype == 23: iNFaces.append(i)
                else: iBEs.append(i)
                i += 1

            if len(iNGons) > 1:
                print("Warning: CheckPyTree: multiple NGON connectivity for zone %s. Please merge NGON connectivities."%z[0])
            if len(iNFaces) > 1:
                print("Warning: CheckPyTree: multiple NFACE connectivity for zone %s. Please merge NFACE connectivities."%z[0])
            if len(iNGons) == 1 and len(iNFaces) == 0:
                msg = 'NFace is missing for zone %s.'%z[0]
                errors += [z, b, msg]
                if verbose: print(msg)

            #if len(BE) > 1:
            #    errors += [z, b, 'Multiple BE connectivity for zone %s.'%z[0]]

            for iBE in iBEs: # check existing vertices
                c = Internal.getNodeFromName1(connects[iBE], 'ElementConnectivity')
                if c[1] is None:
                    print("Warning: CheckPyTree: ElementConnectivity is None (may not be loaded).")
                elif c[1].size > 0:
                    minv = numpy.min(c[1]); maxv = numpy.max(c[1])
                    npts = C.getNPts(z)
                    if minv < 1 or maxv > npts:
                        msg = 'Element connectivity referenced unexisting vertices in zone %s.'%z[0]
                        errors += [z, b, msg]
                        if verbose: print(msg)

            for iNFace in iNFaces: # check positive faces
                c = Internal.getNodeFromName1(connects[iNFace], 'ElementConnectivity')
                if c[1] is None: print("Warning: CheckPyTree: ElementConnectivity is None (may not be loaded).")
                else:
                    minv = numpy.min(c[1])
                    if minv < 1:
                        msg = 'Negative NFace index'
                        errors += [c, connects[iNFace], msg]
                        if verbose: print(msg)

            for iNGon in iNGons: # check existing vertices
                c = Internal.getNodeFromName1(connects[iNGon], 'ElementConnectivity')
                if c[1] is None:
                    print("Warning: CheckPyTree: ElementConnectivity is None (may not be loaded).")
                else:
                    minv = numpy.min(c[1]); maxv = numpy.max(c[1])
                    npts = C.getNPts(z)
                    if minv < 1 or maxv > npts:
                        msg = 'NGON connectivity referenced unexisting vertices in zone %s.'%z[0]
                        errors += [z, b, msg]
                        if verbose: print(msg)
    return errors

#==============================================================================
# Breaks connectivity for multiple BEs
# Adds the Face node if we have a PE and no NFace
# Applies abs(index) for NFaces
#==============================================================================
def _correctElementNodes(t, verbose=True):
    """Correct element nodes and fix connectivity."""
    _correctElementBoundaryNodes(t)
    _cleanBEConnect(t)
    errors = checkElementNodes(t, verbose)
    le = len(errors)//3
    for e in range(le):
        zone = errors[3*e]
        parent = errors[3*e+1]
        msg = errors[3*e+2]
        if msg[0:8] == 'Negative':
            zone[1] = numpy.absolute(zone[1])
        if msg[0:8] == 'Multiple':
            zones = C.breakConnectivity(zone)
            c = Internal.getNodePosition(zone, parent)
            parent[2][c] = zones[0]; parent[2] += zones[1:]
        elif msg[0:5] == 'NFace':
            # Look for PE
            PE = Internal.getNodeFromName2(zone, 'ParentElements')
            if PE is not None:
                Internal._adaptPE2NFace(zone, remove=False)
    if le > 0 and verbose: print("Element node corrected.")
    return None

#===============================================================================
# Corrects boundary connectivity that are at zero (GE[1][1])
#===============================================================================
def _correctElementBoundaryNodes(t):
    """Correct element boundary nodes with zero coordinates."""
    #_correctBCPL2ER(t)

    zones = Internal.getZones(t)
    for z in zones:
        GEl = Internal.getNodesFromType1(z, 'Elements_t')
        maxDim = 0 # dimension elements non BC
        minDim = 3
        for GE in GEl:
            itype = GE[1][0]
            ibc = GE[1][1]
            if ibc == 0:
                if itype >= 3 and itype == 4: maxDim = max(maxDim, 1); minDim = min(minDim, 1)
                if itype >= 5 and itype <= 9: maxDim = max(maxDim, 2); minDim = min(minDim, 2)
                if itype >= 10: maxDim = max(maxDim, 3); minDim = min(minDim, 3)
        if minDim != maxDim:
            for GE in GEl:
                itype = GE[1][0]
                ibc = GE[1][1]
                if ibc == 0:
                    if itype >= 3 and itype == 4 and maxDim > 1: GE[1][1] = 7
                    if itype >= 5 and itype <= 9 and maxDim > 2: GE[1][1] = 7
    return None

#==========================================================================================
#  In a Basic Element mesh, retrieve BCs with ElementRange refering a surface connectivity
#  1/ if BC is defined by a PointList= a set of vertices
#  2/ or if BC is defined by a PointList= a set of face centers
#==========================================================================================
def _correctBCPL2ER(t):
    """Convert BC PointList to ElementRange for boundary faces."""
    import Post.PyTree as P
    for z in Internal.getZones(t):
        zdim = Internal.getZoneDim(z)
        if zdim[0] == 'Unstructured':
            ztype = zdim[3]
            if ztype != 'NGON':
                for zbc in Internal.getNodesFromType2(z, 'BC_t'):
                    bndName = Internal.getName(zbc)
                    #bndType = Internal.getValue(zbc)
                    gcl = Internal.getNodeFromType1(zbc, 'GridLocation_t')
                    PL = Internal.getNodeFromName1(zbc, 'PointList')
                    if PL is not None:
                        if gcl is None or Internal.getValue(gcl)=='Vertex':
                            C._initVars(z, 'tag', 0.)
                            for ind in Internal.getValue(PL)[0]:
                                C.setValue(z, 'tag', ind, 1.)
                            bc = P.exteriorFaces(z)
                            C._rmVars(z, ["tag"])
                            bc = P.selectCells(bc,"{tag}>0",strict=1)
                            Internal._rmNodesFromName(zbc, "PointList")
                            if bc != []:
                                bc[0] = C.getZoneName(bndName)
                                C._mergeConnectivity(z, bc, boundary=1)
                                bcn = Internal.getNodeFromName1(z, bc[0])
                                bcnr = Internal.getNodeFromName1(bcn, 'ElementRange')
                                ER = [bcnr[1][0], bcnr[1][1]]

                        elif Internal.getValue(gcl) == 'FaceCenter':
                            bc_gcname = 'Elements_%s'%(Internal.getName(zbc))
                            bc_gcnode = Internal.getNodeFromName(z, bc_gcname)
                            if bc_gcnode is not None:
                                ER = Internal.getNodeFromName(bc_gcnode, 'ElementRange')
                                if ER is not None: ER = Internal.getValue(ER)

                        if ER is not None:
                            r = numpy.empty((1,2), dtype=Internal.E_NpyInt, order='F')
                            r[0,0] = ER[0]
                            r[0,1] = ER[1]
                            zbc[2].append([Internal.__ELEMENTRANGE__, r, [], 'IndexRange_t'])
                            Internal._rmNodesFromName(zbc, 'GridLocation')
                            Internal._rmNodesFromName(zbc, 'PointList')
    return None

#===============================================================================
# In a NGON mesh, removes BE connectivities
#===============================================================================
def _cleanBEConnect(t):
    """Remove BE connectivities from NGON zones."""
    for z in Internal.getZones(t):
        zdim = Internal.getZoneDim(z)
        if zdim[0] == 'Unstructured':
            if zdim[3] == 'NGON':
                for elt_t in Internal.getNodesFromType1(z, 'Elements_t'):
                    elt_no = Internal.getValue(elt_t)[0]
                    if elt_no != 22 and elt_no != 23:
                        Internal._rmNodesFromName(z, elt_t[0])
    return None

# In a ParentElement, shifts elements if not already the case
# shift=1: add nface shift if possible
# shift=-1: subtract nface shift if possible
def _shiftParentElements(t, shift=1):
    """Shift ParentElements indices by nface."""
    for z in Internal.getZones(t):
        ngon = Internal.getNGonNode(z)
        if ngon is not None:
            PE = Internal.getNodeFromName1(ngon, 'ParentElements')
            if PE is not None and PE[1] is not None:
                n = PE[1]
                if n is not None:
                    np = n[n > 0]
                    emin = numpy.min(np)
                    if emin == 1:
                        if shift == 1:
                            nf = n.size//2
                            np = n+nf
                            PE[1] = numpy.where(np==nf, 0, np)
                    else:
                        if shift == -1:
                            nf = n.size//2
                            np = n-nf
                            PE[1] = numpy.where(np==-nf, 0, np)

    return None

#===============================================================================
# Check non CGNS varnames in FlowSolution_t and BCDataSet
#===============================================================================
def checkCGNSVarNames(t, verbose=True):
    """Check CGNS variable names in FlowSolution_t and BCDataSet."""
    errors = []
    zones = Internal.getZones(t)
    for z in zones:
        # Change on container
        cont = Internal.getNodesFromType1(z, 'FlowSolution_t')
        for c in cont:
            datas = Internal.getNodesFromType1(c, 'DataArray_t')
            for d in datas:
                n = Internal.getCGNSName(d[0])
                if n != d[0]:
                    msg = '%s not a valid CGNS variable name for zone %s.'%(d[0],z[0])
                    errors += [d, c, msg]
                    if verbose: print(msg)
        # Change on BCDataSet (if any)
        bcs = Internal.getNodesFromType2(z, 'BC_t')
        for b in bcs:
            datas = Internal.getBCDataSet(z, b)
            for d in datas:
                n = Internal.getCGNSName(d[0])
                if n != d[0]:
                    msg = '%s not a valid CGNS variable name for BCDataSet in zone %s.'%(d[0],z[0])
                    errors += [d, b, msg]
                    if verbose: print(msg)
    return errors

def _correctCGNSVarNames(t, verbose=True):
    """Correct invalid CGNS variable names."""
    errors = checkCGNSVarNames(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        n = Internal.getCGNSName(node[0])
        node[0] = n
    if le > 0 and verbose: print("CGNS varnames corrected.")
    return None

#===============================================================================
# Check if Coordinates are in fields, change name with + F
#===============================================================================
def checkCoordinatesInFields(t, verbose=True):
    """Check coordinates and rename if in FlowSolution_t."""
    errors = []
    zones = Internal.getZones(t)
    for z in zones:
        # Check GridCoordinates size
        npts = C.getNPts(z)
        cont = Internal.getNodesFromType1(z, 'GridCoordinates_t')
        for c in cont:
            datas = Internal.getNodesFromType1(c, 'DataArray_t')
            for d in datas:
                if d[1] is None: print("CheckPyTree: coordinates is None (may not be loaded).")
                elif d[1].shape != npts:
                    msg = 'zone %s has coordinates of wrong size.'%(z[0])
                    errors += [d, c, msg]
                    if verbose: print(msg)

        # Check if coordinates are in a FlowSolution_t
        cont = Internal.getNodesFromType1(z, 'FlowSolution_t')
        for c in cont:
            datas = Internal.getNodesFromType1(c, 'DataArray_t')
            for d in datas:
                if d[0] == 'CoordinateX' or d[0] == 'CoordinateY' or d[0] == 'CoordinateZ':
                    msg = 'zone %s contains Coordinates in Field.'%(z[0])
                    errors += [d, c, msg]
                    if verbose: print(msg)
        # Change on BCDataSet (if any)
        bcs = Internal.getNodesFromType2(z, 'BC_t')
        for b in bcs:
            datas = Internal.getBCDataSet(z, b)
            for d in datas:
                if d[0] == 'CoordinateX' or d[0] == 'CoordinateY' or d[0] == 'CoordinateZ':
                    msg = 'zone %s contains Coordinates in BCDataSet.'%(z[0])
                    errors += [d, b, msg]
                    if verbose: print(msg)
    return errors

def _correctCoordinatesInFields(t, verbose=True):
    """Rename coordinate variables with 'F' suffix."""
    errors = checkCoordinatesInFields(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        n = node[0]+'F'
        node[0] = n
    if le > 0 and verbose: print("Move Coordinates to CoordinatesF in fields.")
    return None

#===============================================================================
# Check field conformity and location
#===============================================================================
def checkFieldConformity(t, verbose=True):
    """Check field conformity and location."""
    errors = []
    zones = Internal.getZones(t)
    for z in zones:
        zdim = Internal.getZoneDim(z)
        npts = C.getNPts(z)
        ncells = C.getNCells(z)
        # Check FlowSolution containers
        cont = Internal.getNodesFromType1(z, 'FlowSolution_t')
        for c in cont:
            loc = Internal.getNodeFromType1(c, 'GridLocation_t')
            if loc is None: loc = npts
            elif Internal.getValue(loc) == 'CellCenter': loc = ncells
            elif Internal.getValue(loc) == 'Vertex': loc = npts
            else: loc = npts
            datas = Internal.getNodesFromType1(c, 'DataArray_t')
            for d in datas:
                if d[1] is None: continue # not loaded
                if d[1].size != loc:
                    msg = 'Field %s has not the right size for field in zone %s.'%(d[0],z[0])
                    errors += [d, c, msg]
                    if verbose: print(msg)
                elif zdim[0] == 'Structured': # check numpy shape
                    shape = d[1].shape # actual shape
                    if zdim[4] == 3 and len(shape) != 3:
                        shapet = (zdim[1],zdim[2],zdim[3]) # target shape
                        msg = 'Field %s has not the right shape %s for field in structured zone %s.'%(d[0],str(shapet),z[0])
                        errors += [d, c, msg]
                        if verbose: print(msg)
                    elif zdim[4] == 2 and len(shape) != 2:
                        shapet = (zdim[1],zdim[2]) # target shape
                        msg = 'Field %s has not the right %s shape for field in structured zone %s.'%(d[0],str(shapet),z[0])
                        errors += [d, c, msg]
                        if verbose: print(msg)
                    elif zdim[4] == 1 and len(shape) != 1:
                        shapet = (zdim[1]) # target shape
                        msg = 'Field %s has not the right shape %s for field in structured zone %s.'%(d[0],str(shapet),z[0])
                        errors += [d, c, msg]
                        if verbose: print(msg)
                    elif loc == npts and (shape[0] != zdim[1] or shape[1] != zdim[2] or shape[1] != zdim[3]):
                        msg = 'Field %s has not the right shape %s for field in structured zone %s.'%(d[0],str(shapet),z[0])
                        errors += [d, c, msg]
                        if verbose: print(msg)
                    elif loc == ncells and (shape[0] != zdim[1]-1 or shape[1] != max(zdim[2]-1,1) or shape[1] != max(zdim[3]-1,1)):
                        shapet = (zdim[1]-1, max(zdim[2]-1,1), max(zdim[3]-1,1)) # target shape
                        msg = 'Field %s has not the right shape %s for field in structured zone %s.'%(d[0],str(shapet),z[0])
                        errors += [d, c, msg]
                        if verbose: print(msg)
                elif zdim[0] == 'Unstructured': # check numpy shape
                    shape = d[1].shape
                    if len(shape) != 1:
                        msg = 'Field %s has not the right shape %s for field in structured zone %s.'%(d[0],str(shapet),z[0])
                        errors += [d, c, msg]
                        if verbose: print(msg)

        # Check BCDataSet (if any)
        bcs = Internal.getNodesFromType2(z, 'BC_t')
        for b in bcs:
            datas = Internal.getBCDataSet(z, b)
            for d in datas:
                if d[1] is None: continue
                sh = d[1].shape
                if len(sh) != 1 or sh[0] != d[1].size:
                    msg = 'BCDataSet %s has incorrect shape for field in structured zone %s.'%(d[0], z[0])
                    errors += [d, c, msg]
                    if verbose: print(msg)
    return errors

def _correctFieldConformity(t, verbose=True):
    """Fix field size and location mismatches."""
    errors = checkFieldConformity(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        parent = errors[3*e+1]
        msg = errors[3*e+2]
        if 'not the right shape' in msg: # field
            import re, ast
            match = re.search(r"\((.*?)\)", msg)
            tuplestr = match.group(0)
            sh = ast.literal_eval(tuplestr)
            node[1] = node[1].reshape(sh)
        elif 'incorrect shape' in msg: # bcdataset
            node[1] = node[1].reshape(-1)
        else:
            c = Internal.getNodePosition(node, parent)
            del parent[2][c]
    if le > 0 and verbose: print("Changed shape or deleted field.")
    return None

#===============================================================================
# Check NAN in fields
#===============================================================================
def checkNAN(t, verbose=True):
    """Check for NaN values in fields."""
    errors = []
    zones = Internal.getZones(t)
    for z in zones:
        vars = C.getVarNames(z)[0]
        for v in vars:
            isFinite = C.isFinite(z, v)
            if not isFinite:
                d = Internal.getZoneName2(z, v)
                msg = 'Field %s of zone %s has NAN values.'%(v,z[0])
                errors += [d, v, msg]
                if verbose: print(msg)
    return errors

def _correctNAN(t, verbose=True):
    """Replace NaN values with zeros."""
    errors = checkNAN(t, verbose)
    le = len(errors)//3
    for e in range(le):
        node = errors[3*e]
        field = errors[3*e+1]
        C._setNANValuesAt(node, field, 0.)
    if le > 0 and verbose: print("NAN values replaced with zeros.")