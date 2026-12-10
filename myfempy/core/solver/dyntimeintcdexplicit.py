from __future__ import annotations

from numpy import array, float64, linspace, pi, unique, zeros, sort, sqrt, zeros_like
from numpy.linalg import solve
from scipy.sparse.linalg import splu, eigsh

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


class DynamicTimeIntegrationCDExplicity(Solver):
    """
    Dynamic Time Integration Central Difference Explicit Response System Trasient Solver Class <ConcreteClassService>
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
        return zeros(
            (nodedof * nodetot, len(unique(constrains[:, 3][constrains[:, 3] != 0]))),
            dtype=float64,
        )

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

        U = zeros((fulldofs, NStep+1), dtype=float64)
        dU = zeros((fulldofs, NStep+1), dtype=float64)
        ddU = zeros((fulldofs, NStep+1), dtype=float64)

        # U0 = zeros((fulldofs), dtype=float64)
        # dU0 = zeros((fulldofs), dtype=float64)

        sK = stiffness[:, freedof][freedof, :]
        sM = mass[:, freedof][freedof, :]
        sF = forcelist[freedof, :]

        # Amortecimento de Rayleigh
        LAMB = eigsh(A=sK, M=sM, k=max(modeEnd, 2), sigma=1e-9,
                        which="LM", return_eigenvectors=False)
        WN_rad = sort(sqrt(LAMB))
        a_ray, b_ray = DynamicTimeIntegrationCDExplicity.__rayleigh_from_zeta(
            WN_rad[0], WN_rad[-1], fdam, fdam)
        sC = a_ray * sM + b_ray * sK
                
        w_max = WN_rad[-1]
        
        xi_max = a_ray / (2 * w_max) + b_ray * w_max / 2
        deltaTcri = (2 / w_max) * (sqrt(1 + xi_max**2) - xi_max)

        if deltaT > deltaTcri:
            print('dT_cri: ', deltaTcri)
            print('The value of deltaT is greater than the value of deltaTcri!!!')
            print('The solution may contain numerical instabilities')
            print('Reduce the value of deltaT')
        
        # U0 = Uc[constdof, 0]

        # Const.
        a0 = 1 / deltaT**2
        a1 = 1 / (2 * deltaT)
        a2 = 2 * a0
        a3 = 1 / a2

        U0 = U[freedof, 0] - deltaT * dU[freedof, 0] + a3 * ddU[freedof, 0]

        # Matrizes constantes (calculadas uma única vez)
        Meff   = (a0 * sM + a1 * sC).tocsc()   # massa efetiva
        lu   = splu(Meff)                      # fatoração única
        Keff = (sK - a2 * sM).tocsr()
        Ceff   = (a0 * sM - a1 * sC).tocsr()

        Reff = zeros((fulldofs, NStep), dtype=float64)
        for tt in range(NStep):
            printSolverStep((tt+1)/NStep)
            try:
                Reff[freedof, tt] = sF[:, tt] - Keff @ U[freedof, tt] - Ceff @ U0
                U[freedof, tt + 1] = lu.solve(Reff[freedof, tt])
            except:
                raise RuntimeError(f"solver não convergiu no passo {tt})")
            ddU[freedof, tt] = a0 * (U0 - 2 * U[freedof, tt] + U[freedof, tt + 1])
            dU[freedof, tt]  = a1 * (U[freedof, tt + 1] - U0)
            U0 = U[freedof, tt]
        
        solution["U"] = U
        # solution["dU"] = dU
        # solution["ddU"] = ddU
        solution["STEP"] = time_range
        return solution

    def __rayleigh_from_zeta(w1, w2, z1, z2):
        """alpha, beta para zeta = z1 em w1 e z2 em w2 (resolve o sistema 2x2)."""
        A = 0.5*array([[1/(w1+1E-30), w1], [1/w2, w2]])
        return solve(A, [z1, z2])
