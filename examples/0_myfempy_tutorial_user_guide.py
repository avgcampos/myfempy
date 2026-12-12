"""
==============================================================================
MYFEMPY example runscript
==============================================================================
@File    :   0_myfempy_tutorial_user_guide.py
@Date    :   2026/12/10
@Author  :   Antonio V. G. Campos
@Description : This example can be used as an initial analysis to test the complete
installation of the myfempy code. A user's guide is available on web to verify the program's
compatibility. See the user guide or _help_ for more information about commands.

Usage: >>> python 0_myfempy_tutorial_user_guide.py
"""

import sys
# setting path
sys.path.append('../myfempy')

# Import the analysis factory function from myfempy.
from myfempy import newAnalysis
# Import the steady-state linear analysis class from myfempy.
from myfempy import SteadyStateLinear

# Initialize the finite element analysis object configured for steady-state linear analysis.
fea = newAnalysis(SteadyStateLinear)

# Define material properties dictionary.
mat = {
    # Material identifier name.
    'NAME': 'material',
    # Elastic modulus (Young's modulus) along the x-axis.
    'EXX': 1000,
    # Poisson's ratio in the xy-plane.
    'VXY': 0.3
}

# Define geometry properties dictionary.
geo = {
    # Geometry identifier name.
    'NAME':'geo',
    # Plate thickness value.
    'THICKN': 0.1,
}

# Define node coordinates as a list of [node_id, x, y, z] for a 3x3 grid.
nodes = [
    # Node 1 at (0, 0, 0).
    [1,     0.00,   0.00,   0.00],
    # Node 2 at (1, 0, 0).
    [2,     1.00,   0.00,   0.00],
    # Node 3 at (2, 0, 0).
    [3,     2.00,   0.00,   0.00],
    # Node 4 at (0, 1, 0).
    [4,     0.00,   1.00,   0.00],
    # Node 5 at (1, 1, 0).
    [5,     1.00,   1.00,   0.00],
    # Node 6 at (2, 1, 0).
    [6,     2.00,   1.00,   0.00],
    # Node 7 at (0, 2, 0).
    [7,     0.00,   2.00,   0.00],
    # Node 8 at (1, 2, 0).
    [8,     1.00,   2.00,   0.00],
    # Node 9 at (2, 2, 0).
    [9,     2.00,   2.00,   0.00],
        ]

# Define element connectivity as [elem_id, mat_id, geo_id, n1, n2, n3, n4].
conec = [
    # Element 1 connecting nodes 1, 2, 5, and 4.
    [1, 1, 1, 1, 2, 5, 4],
    # Element 2 connecting nodes 2, 3, 6, and 5.
    [2, 1, 1, 2, 3, 6, 5],
    # Element 3 connecting nodes 4, 5, 8, and 7.
    [3, 1, 1, 4, 5, 8, 7],
    # Element 4 connecting nodes 5, 6, 9, and 8.
    [4, 1, 1, 5, 6, 9, 8],
        ]

# Assemble the complete model configuration dictionary.
modeldata = {
    # Mesh settings using manual coordinates and connectivity.
    'MESH':{
        # Use manually provided mesh data.
        'TYPE':'manual',
        # Pass nodal coordinates list.
        'COORD':nodes,
        # Pass element incidence list.
        'INCI':conec
    },

    # Element type and shape configuration.
    'ELEMENT':{
        # Structural plane element formulation.
        'TYPE':'structplane',
        # Four-node quadrilateral element shape.
        'SHAPE':'quad4',
        # Optional Gauss quadrature order (currently commented out).
        # 'INTGAUSS':2,
    },

    # Material model configuration.
    'MATERIAL':{
        # Plane stress formulation.
        'MAT':'planestress',
        # Isotropic material behavior.
        'TYPE':'isotropic',
        # List of material dictionaries to apply.
        'PROPMAT':[mat]
    },

    # Geometry model configuration.
    'GEOMETRY':{
        # Thickness-based geometry.
        'GEO':'thickness',
        # List of geometry dictionaries to apply.
        'PROPGEO':[geo]
    }
}

# Build the finite element model from modeldata.
fea.Model(modeldata)

# Define an edge force load dictionary.
force = {
    # Force applied along an edge.
    'TYPE': 'forceedge',
    # Degree of freedom loaded (force in x).
    'DOF': 'fx',
    # Edge selection direction criterion.
    'DIR': 'edgex',
    # Target location at x = 2.0 (y = 999 acts as an open/wildcard bound along y, z = 0).
    'LOC': {'x': 2.0, 'y': 999, 'z': 0},
    # Force magnitude value list.
    'VAL': [100],
    }

# Define a fixed boundary condition dictionary.
bcfix = {
    # Fixed support type.
    'TYPE': 'fixed',
    # Constrain all available degrees of freedom.
    'DOF': 'full',
    # Edge selection direction criterion.
    'DIR': 'edgex',
    # Target location at x = 0 (y = 999 acts as an open/wildcard bound along y, z = 0).
    'LOC': {'x': 0, 'y': 999, 'z': 0},
    }

# Assemble the physics configuration dictionary.
physicdata = {
    # Physics domain, loads, and boundary conditions.
    'PHYSIC':{
        # Structural physics domain.
        'DOMAIN':'structural',
        # List of applied loads.
        'LOAD':[force],
        # List of applied boundary conditions.
        'BOUNDCOND':[bcfix]
    }
}

# Apply loads and boundary conditions to the analysis model.
fea.Physic(physicdata)

# Configure preview rendering settings.
previewset = {
    # Render options dictionary.
    'RENDER':{
        # Base output file name.
        'filename':'Tutorial',
        # Display the preview plot window.
        'show':True,
        # Plot scaling factor.
        'scale':8,
        # Save preview plot as a PNG image.
        'savepng':True,
        # Draw element edges/lines.
        'lines':True,
        # Show node and/or element numbers.
        'numb': True
    }
}
# Render a preview of the model before solving.
fea.PreviewAnalysis(previewset)

# Configure solver step settings.
solverset = {
    # Analysis stepping parameters from 0 to 1 in steps of 1.
    'STEPSET':{
        # Starting step.
        'start':0,
        # Ending step.
        'end':1,
        # Step increment.
        'step':1
    },
}

# Run the finite element solver and store raw solution output.
solverdata = fea.Solve(solverset)

# Optional debug line to print nodal displacement solution U.
# print(solverdata['solution']['U'])

# Configure post-processing computations, plots, and reports.
postprocset = {"SOLVERDATA": solverdata,
                # Compute structural displacements and stresses.
                "COMPUTE": {'structural': {'displ': True, 'stress': True}},
                # Plot display and PNG export settings.
                "POSTSET": {'show': True, 'filename': 'Tutorial', 'savepng': True},
                # Logging and data report extraction flags.
                "REPORT": {'log': True, 'get':{
                        # Number of elements.
                        'nelem': True,
                        # Number of nodes.
                        'nnode': True,
                        # Element incidence table.
                        'inci': True,
                        # Nodal coordinates table.
                        'coord':True,
                        # Material table.
                        'tabmat':True,
                        # Geometry table.
                        'tabgeo':True,
                        # Boundary condition list.
                        'bc_list':True,
                        # Load list.
                        'lo_list':True,
                        # Displacement list.
                        'u_list': True,
                    },
            }}
# Execute post-processing and store computed results and reports.
postprocdata = fea.PostProcess(postprocset)

# Optional debug line to print element x-stress values for step 1 (index 0).
# print('STRESS_XX STEP 1: ', postprocdata['compute']['STRESS']['STRESS_XX'][0]['ELEMVAL'])
