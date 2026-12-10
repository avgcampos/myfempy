from __future__ import annotations

from numpy import array, float64, linspace, arange, pi, unique, zeros, sort, sqrt, minimum, inf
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


class DynamicTimeIntegrationEulerImplicit(Solver):
    """
    Dynamic Time Integration Euler Implicit Response First Order System Transient Solver Class <ConcreteClassService>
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
        K = assembly["stiffness"]
        C = assembly["mass"]          
        F = assembly["loads"]
        Tc = assembly["bcdirnh"]
        freedof = constrainsdof["freedof"]
        constdof = constrainsdof["constdof"]

        stepset = solverset["STEPSET"]
        deltaT = stepset["step"]
        NStep = setSteps(stepset)
        time_range = linspace(stepset["start"], stepset["end"], NStep + 1)

        # Partições
        Cff = C[freedof, :][:, freedof].tocsc()
        Cfc = C[freedof, :][:, constdof].tocsr()
        Kff = K[freedof, :][:, freedof].tocsc()
        Kfc = K[freedof, :][:, constdof].tocsr()
        sF = F[freedof, :]
        
        T = zeros((fulldofs, NStep + 1), dtype=float64)

        T[:, 0] = Tc[:, 0]
        T[constdof, 0] = Tc[constdof, 0]

        # matriz efetiva, fatorada uma única vez
        A = (Cff / deltaT + Kff).tocsc()
        lu = splu(A, permc_spec="MMD_AT_PLUS_A")

        for tt in range(NStep):
            printSolverStep((tt + 1) / NStep)

            T0 = Tc[constdof, tt - 1] if tt > 0 else Tc[constdof, 0]
            T1 = Tc[constdof, tt]
            T[constdof, tt + 1] = T1

            RC0 = -(Kfc @ T1) - (Cfc @ (T1 - T0)) / deltaT
            RC = (Cff @ T[freedof, tt]) / deltaT + sF[:,tt] + RC0
            
            try:
                T[freedof, tt + 1] = lu.solve(RC)
            except:
                raise RuntimeError(f"solver não convergiu no passo {tt})")

        solution["U"] = T
        solution["STEP"] = time_range
        return solution