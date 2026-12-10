from __future__ import annotations

import numpy as np

from myfempy.core.physic.physics import Physics
from myfempy.core.utilities import get_nodes_from_list
from myfempy.core.physic.bcstruct import BoundCondStruct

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


class BoundCondThermal(Physics):
    """Structural Load Class <ConcreteClassService>"""

    def getBCApply(Model, bclist):
        boncdnodeaply = np.zeros((1, 4))

        if bclist["TYPE"] == "insulated":
            bcapp = BoundCondStruct.BCFixed(Model, bclist)
            boncdnodeaply = np.append(boncdnodeaply, bcapp, axis=0)

        elif bclist["TYPE"] == "temperature":
            bcapp = BoundCondStruct.BCDispl(Model, bclist)
            boncdnodeaply = np.append(boncdnodeaply, bcapp, axis=0)

        else:
            pass
        boncdnodeaply = boncdnodeaply[1::][::]
        return boncdnodeaply