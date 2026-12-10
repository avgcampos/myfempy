from __future__ import annotations

from numpy import (abs, array, array2string, ndarray, dot, float64,  isin,
                   int32, ix_, sqrt, unique, where, zeros)

from myfempy.core.elements.structPlane import StructuralPlane
from myfempy.core.utilities import (gauss_points, get_elemen_from_nodelist,
                                    get_nodes_from_list)

INT32 = int32
FLT64 = float64

from myfempy.core.elements.element import Element
from myfempy.core.utilities import gauss_points

__docformat__ = "google"

__doc__ = """
This Python file is part of myfempy project.

myfempy is a python package based on finite element method to multiphysics
analysis. The code is open source and *intended for educational and scientific
purposes only, not recommended to commercial use. The name myfempy is an acronym
for MultiphYsics Finite Elements Module to PYthon. You can help us by contributing
with the main project, send us a mensage on https://github.com/avgcampos/myfempy/discussions/10
If you use myfempy in your research, the  developers would be grateful if you 
could cite in your work.
																		
The code is written by Antonio Vinicius Garcia Campos.                                  
																		
A github repository, with the most up to date version of the code,      
can be found here: https://github.com/avgcampos/myfempy.                 
																		
The code is open source and intended for educational and scientific     
purposes only. If you use myfempy in your research, the developers      
would be grateful if you could cite this. The myfempy project is published
under the GPLv3, see the myfempy LICENSE on
https://github.com/avgcampos/myfempy/blob/main/LICENSE.
																		
Disclaimer:                                                             
The authors reserve all rights but do not guarantee that the code is    
free from errors. Furthermore, the authors shall not be liable in any   
event caused by the use of the program.

"""

_ELEMENT_SET = {
    "def": "2D-space 1-node_dofs",
    "key": "plane",
    "id": 21,
    "dofs": {
        "d": {"t": 1},
        "f": {"heatflux": 1, "convectionfluid": 2, "heat2fluid": 15},
    },
    "tensor": ["qxx", "qyy"],
    "H": array([[1, 0], [0, 1]], dtype=INT32),
}


class HeatPlane(Element):
    """Plane Heat Element Class <ConcreteClassService>"""

    def getElementSet():
        return _ELEMENT_SET

    # @profile
    def getStifLinearMat(
        inci,
        coord,
        tabmat,
        tabgeo,
        elementcoord,
        C,
        elemdof,
        getIntNumK,
        intgauss,
        pt,
        wt,
        element_number,
    ):
        elem_set = HeatPlane.getElementSet()
        H = elem_set["H"]
        nodedof = len(elem_set["dofs"]["d"])
        t = tabgeo[int(inci[element_number, 3] - 1)]["THICKN"]
        K_elem_mat = zeros((elemdof, elemdof), dtype=FLT64)
        K_elem_mat = getIntNumK(
            pt, wt, intgauss, elementcoord, elemdof, nodedof, H, C, t
        )
        return K_elem_mat

    def getMassConsistentMat(
        inci,
        coord,
        tabmat,
        tabgeo,
        elementcoord,
        R,
        elemdof,
        getIntNumM,
        intgauss,
        pt,
        wt,
        element_number,
    ):
        elem_set = StructuralPlane.getElementSet()
        nodedof = len(elem_set["dofs"]["d"])
        if R is None or type(R) is ndarray:
            R = tabmat[int(inci[element_number, 2]) - 1]["RHO"]
        C = tabmat[int(inci[element_number, 2]) - 1]["SHC"]
        CR = C * R
        t = tabgeo[int(inci[element_number, 3] - 1)]["THICKN"]
        M_elem_mat = zeros((elemdof, elemdof), dtype=FLT64)
        M_elem_mat = getIntNumM(pt, wt, intgauss, elementcoord, elemdof, nodedof, CR, t)
        return M_elem_mat

    def getUpdateMatrix(Model, matrix, addval):
        nodedof = Model.modelinfo["nodedof"]
        type_shape = Model.modelinfo["shape"]
        edof = Model.modelinfo["elemdof"]
        intgauss = Model.intgauss
        nodelistconv = unique(addval[:, 0])
        elmlist = get_elemen_from_nodelist(Model.inci, nodelistconv)
        for ee in range(len(elmlist)):
            nodelist = Model.shape.getNodeList(Model.inci, elmlist[ee] - 1)
            elementcoord = Model.shape.getNodeCoord(Model.coord, nodelist)
            t = Model.tabgeo[int(Model.inci[elmlist[ee] - 1, 3] - 1)]["THICKN"]
            test = isin(nodelist, nodelistconv, assume_unique=True)
            nodes_conec = where(test == True)[0]
            if len(nodes_conec) < 2:
                pass
            else:
                idx_conec = array2string(nodes_conec)
                get_side = Model.shape.getSideAxis(idx_conec[1:-1])
                pt, wt = gauss_points(type_shape, intgauss)
                loc = Model.shape.getLocKey(nodelist, nodedof)
                h = addval[0, 2]
                Kh = zeros((edof, edof))
                for ip in range(intgauss):
                    for jp in range(intgauss):
                        points = Model.shape.getIsoParaSide(get_side, pt[ip])
                        N = Model.shape.getShapeFunctions(array(points), nodedof)
                        J = Model.shape.getJacobian(array(points), elementcoord)
                        detJ_e = Model.shape.getEdgeLength(J, get_side)
                        Kh += (
                            dot(N.transpose(), N)
                            * h
                            * t
                            * abs(detJ_e)
                            * wt[ip]
                            * wt[jp]
                        )
                matrix[ix_(loc, loc)] += Kh
        return matrix

    def getElementDeformation(U, modelinfo):
        nodetot = modelinfo["nnode"]
        nodedof = modelinfo["nodedof"]
        Udef = zeros((nodetot, 1), dtype=FLT64)
        for nn in range(1, nodetot + 1):
            Udef[nn - 1, 0] = U[nodedof * nn - 1]
        return Udef

    def setTitleDeformation():
        return "TEMPERATURE"

    def getElementVolume(
        inci, tabgeo, getVOL, type_shape, element_coord, element_number
    ):
        return StructuralPlane.getElementVolume(
            inci, tabgeo, getVOL, type_shape, element_coord, element_number
        )
