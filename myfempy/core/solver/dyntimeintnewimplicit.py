from __future__ import annotations

from numpy import array, float64, linspace, arange, pi, unique, zeros, sort, sqrt, dot
from numpy.linalg import solve
from scipy.sparse import issparse
from scipy.sparse.linalg import eigsh, splu

from myfempy.core.solver.assemblerSR import AssemblerSR
from myfempy.core.solver.assemblerMP import AssemblerMP
# from myfempy.core.solver.dyneigen import DynamicEigenLinear
from myfempy.core.solver.solver import Solver
from myfempy.core.utilities import setSteps, printSolverStep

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


class DynamicTimeIntegrationNewmarkImplicit(Solver):
    """
    Dynamic Time Integration Newmark(alpha, delta) Implicit Response System Transient Solver Class <ConcreteClassService>
    """

    def getMatrixAssembler(
        Model,
        inci=None,
        coord=None,
        tabmat=None,
        tabgeo=None,
        intgauss=None,
        MP=None,
        max_workers=None,
    ):
        matrix = dict()
        if MP:
            matrix["stiffness"] = AssemblerSR.getGlobalMatrixAssemblerMP(
                Model,
                Model.element.getStifLinearMat,
                Model.shape.getIntNumK,
                inci,
                coord,
                tabmat,
                tabgeo,
                intgauss,
                max_workers,
            )
            matrix["mass"] = AssemblerMP.getGlobalMatrixAssembler(
                Model,
                Model.element.getMassConsistentMat,
                Model.shape.getIntNumM,
                inci,
                coord,
                tabmat,
                tabgeo,
                intgauss,
                max_workers,
            )
        else:
            matrix["stiffness"] = AssemblerSR.getGlobalMatrixAssembler(
                Model,
                Model.element.getStifLinearMat,
                Model.shape.getIntNumK,
                inci,
                coord,
                tabmat,
                tabgeo,
                intgauss,
            )
            matrix["mass"] = AssemblerSR.getGlobalMatrixAssembler(
                Model,
                Model.element.getMassConsistentMat,
                Model.shape.getIntNumM,
                inci,
                coord,
                tabmat,
                tabgeo,
                intgauss,
            )
        return matrix

    def getLoadAssembler(loadaply, nodetot, nodedof):
        return AssemblerSR.getLoadAssembler(loadaply, nodetot, nodedof)

    def getConstrains(constrains, nodetot, nodedof):
        return AssemblerSR.getConstrains(constrains, nodetot, nodedof)

    def getDirichletNH(constrains, nodetot, nodedof):
        return AssemblerSR.getDirichletNH(constrains, nodetot, nodedof)
    
    def runSolve(Model, Physic, assembly, constrainsdof, solverset):
        fulldofs = Model.modelinfo["fulldofs"]

        solution = dict()
        stiffness = assembly["stiffness"]
        mass = assembly["mass"]
        forcelist = assembly["loads"]
        Uc = assembly["bcdirnh"]
        freedof = constrainsdof["freedof"]
        constdof = constrainsdof["constdof"]

        stepset = solverset["STEPSET"]
        deltaT = stepset["step"]
        NStep = setSteps(stepset)
        modeEnd = stepset["modeEnd"]
        time_range = linspace(stepset["start"], stepset["end"], NStep + 1)

        fdam = solverset.get("DAMP", 0.0)
        alphaA = solverset.get("ALPHA", 0.25)
        deltaD = solverset.get("DELTA", 0.5)

        U = zeros((fulldofs, NStep + 1), dtype=float64)
        dU = zeros((fulldofs, NStep + 1), dtype=float64)
        ddU = zeros((fulldofs, NStep + 1), dtype=float64)

        sK = stiffness[:, freedof][freedof, :].tocsc()
        sM = mass[:, freedof][freedof, :].tocsc()
        sF = forcelist[freedof, :]
        sF0 = forcelist[freedof, 0] - (stiffness[freedof, :][:, constdof] @ Uc[constdof, 0])
        sF[:,0] = sF0

        # Amortecimento de Rayleigh
        LAMB = eigsh(A=sK, M=sM, k=max(modeEnd, 2), sigma=1e-9,
                        which="LM", return_eigenvectors=False)
        WN_rad = sort(sqrt(LAMB))
        a_ray, b_ray = DynamicTimeIntegrationNewmarkImplicit.__rayleigh_from_zeta(
            WN_rad[0], WN_rad[-1], fdam, fdam)
        sC = a_ray * sM + b_ray * sK

        # Constantes de Newmark
        a0 = 1.0 / (alphaA * deltaT**2)
        a1 = deltaD / (alphaA * deltaT)
        a2 = 1.0 / (alphaA * deltaT)
        a3 = 1.0 / (2.0 * alphaA) - 1.0
        a4 = deltaD / alphaA - 1.0
        a5 = (deltaT / 2.0) * (deltaD / alphaA - 2.0)
        a6 = deltaT * (1.0 - deltaD)
        a7 = deltaD * deltaT

        U[freedof, 0] = splu(sK).solve(sF0)
        U[constdof, 0] = Uc[constdof, 0]
        U0 = U[freedof, 0]
        dU0 = dU[freedof, 0]
        ddU0 = splu(sM).solve(sF[:,0] - sK @ U0 - sC @ dU0)
        ddU[freedof, 0] = ddU0

        # Rigidez efetiva, fatorada uma única vez
        Keff = (sK + a0 * sM + a1 * sC).tocsc()
        lu = splu(Keff, permc_spec="MMD_AT_PLUS_A")
        sM = sM.tocsr()

        for tt in range(NStep):
            printSolverStep((tt + 1) / NStep)
            try:
                Rt = (sF[:,tt]
                        + sM @ (a0 * U0 + a2 * dU0 + a3 * ddU0)
                        + sC @ (a1 * U0 + a4 * dU0 + a5 * ddU0))
                U0t = lu.solve(Rt)
            except:
                raise RuntimeError(f"solver não convergiu no passo {tt})")
            ddU0t = a0 * (U0t - U0) - a2 * dU0 - a3 * ddU0
            dU0t = dU0 + a6 * ddU0 + a7 * ddU0t

            U0, dU0, ddU0 = U0t, dU0t, ddU0t

            U[freedof, tt + 1] = U0
            dU[freedof, tt + 1] = dU0
            ddU[freedof, tt + 1] = ddU0

        solution["U"] = U
        # solution["dU"] = dU
        # solution["ddU"] = ddU
        solution["STEP"] = time_range
        return solution

    def __rayleigh_from_zeta(w1, w2, z1, z2):
        """Calcula alpha e beta para razão de amortecimento z1 em w1 e z2 em w2."""
        denom_w1 = w1 if abs(w1) > 1e-12 else 1e-12
        denom_w2 = w2 if abs(w2) > 1e-12 else 1e-12
        A = 0.5 * array([[1.0 / denom_w1, w1], [1.0 / denom_w2, w2]], dtype=float64)
        return solve(A, array([z1, z2], dtype=float64))