from __future__ import absolute_import

# API MAIN
from .api.main import newAnalysis
# API CLASS
from .core.mesh.mesh import Mesh
from .core.elements.element import Element
from .core.shapes.shape import Shape
from .core.material.material import Material
from .core.geometry.geometry import Geometry
from .core.physic.physics import Physics
# API CLASS SET MATERIAL
from .core.material.planestress import PlaneStress
from .core.material.planestrain import PlaneStrain
from .core.material.solidelastic import SolidElastic
from .core.material.uniaxialstress import UniAxialStress
from .core.material.heatplane import HeatPlane
from .core.material.heatsolid import HeatSolid
# API SOLVER
from .core.solver.cyclicsymm import StaticLinearCyclicSymm
from .core.solver.dyneigen import DynamicEigenLinear
from .core.solver.dynharmonicresponse import DynamicHarmonicResponseLinear
from .core.solver.dynmodesuperposition import DynamicModeSuperposition
from .core.solver.dyneigenSimpleSys import DynamicEigenLinearSimpleSys
# from .core.solver.homogenplanefullcell import HomogenizationPlane
from .core.solver.homogenplaneinfperiodic import HomogenizationPlaneBCPeriodic
from .core.solver.phonocrystalinplane import PhononicCrystalPlaneBCPeriodic
from .core.solver.steadystatelinear import SteadyStateLinear
from .core.solver.steadystatelineariterative import SteadyStateLinearIterative
# from .core.solver.dyntimeintcdexplicity import DynamicTimeIntegrationCDExplicit # ERROR !!!
from .core.solver.dyntimeintnewimplicit import DynamicTimeIntegrationNewmarkImplicit
from .core.solver.dyntimeinteulerimplicit import DynamicTimeIntegrationEulerImplicit
# VERSION
from .utils.utils import get_version, get_about

__version__ = get_version()
__author__ = "Antonio Vinicius Garcia Campos"
__license__ = "GPLv3"
__email__ = "antviniciuscampos@gmail.com"

__docformat__ = "google"
__doc__ = get_about

__all__ = [
    "__version__",
    "newAnalysis",
    "SteadyStateLinear",
    "SteadyStateLinearIterative",
    "DynamicEigenLinear",
    "DynamicEigenLinearSimpleSys",
    "DynamicHarmonicResponseLinear",
    "DynamicModeSuperposition",
    # "DynamicTimeIntegrationCDExplicity",
    "DynamicTimeIntegrationNewmarkImplicit",
    "DynamicTimeIntegrationEulerImplicit",
    "StaticLinearCyclicSymm",
    # "HomogenizationPlane",
    "HomogenizationPlaneBCPeriodic",
    "PhononicCrystalPlaneBCPeriodic",
    "PlaneStress",
    "PlaneStrain",
    "UniAxialStress",
    "SolidElastic",
    "HeatPlane",
    "HeatSolid",
    "Mesh",
    "Element",
    "Shape",
    "Material",
    "Geometry",
    "Physics",
]
