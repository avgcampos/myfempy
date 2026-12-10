'''
Geração da malha com gmsh

Necessario instalação prévia do gmsh (não nativo do myfempy)

'''

# Imports

from myfempy import newAnalysis
from myfempy import SteadyStateLinearIterative

fea = newAnalysis(SteadyStateLinearIterative)

# Definição do material, geometria 

mat = {
    "NAME": "material",
    }

geo = {
    "NAME": "geometria",
    "THICKN": 1.0
    }


# Retangulo estado plano (malha quad 4) 100 x 50 mm


points = [[0, 0, 0],
          [100, 0, 0],
          [100, 50, 0],
          [0, 50, 0]]

lines = [[1, 2],
         [2, 3],
         [3, 4],
         [4, 1]]

plane = [[1, 2, 3, 4]]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'meshconfig': {
            'mesh': 'quad4',   #quad4
            'sizeelement': 20,
            # 'extrude': 20,
            'meshmap': {'on': True,
                        'edge':'all', #'all'
                        # "numbernodes": [50],
            }
            # 'reordermesh': True,
            }
    },

    "ELEMENT": {
        'TYPE': 'structplane',
        'SHAPE': 'quad4',
        # 'INTGAUSS': 4,
    },

    "MATERIAL": {
        "MAT": 'planestress',
        "TYPE": 'isotropic',
        "PROPMAT": [mat],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_basic_1', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)

# Placa L estado plano (malha quad 4) 100 x 100 mm

points = [[0, 0, 0],
          [100, 0, 0],
          [100, 50, 0],
          [50, 50, 0],
          [50, 100, 0],
          [0, 100, 0],
          ]

lines = [[1, 2],
         [2, 3],
         [3, 4],
         [4, 5],
         [5, 6],
         [6, 1],
         ]

plane = [[1, 2, 3, 4, 5, 6]]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'meshconfig': {
            'mesh': 'quad4',   #quad4
            'sizeelement': 20,
            # 'extrude': 20,
            'meshmap': {'on': True,
                        'edge':'all', #'all'
                        # "numbernodes": [50],
            }
            # 'reordermesh': True,
            }
    },

    "ELEMENT": {
        'TYPE': 'structplane',
        'SHAPE': 'quad4',
        # 'INTGAUSS': 4,
    },

    "MATERIAL": {
        "MAT": 'planestress',
        "TYPE": 'isotropic',
        "PROPMAT": [mat],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_basic_2', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)

# Placa H estado plano (malha quad 4) 100 x 100 mm

points = [
    [0, 0, 0],
    [20, 0, 0],
    [20, 30, 0],
    [80, 30, 0],
    [80, 0, 0],
    [100, 0, 0],
    [100, 100, 0],
    [80, 100, 0],
    [80, 70, 0],
    [20, 70, 0],
    [20, 100, 0],
    [0, 100, 0],
    ]

lines = [[1, 2],
         [2, 3],
         [3, 4],
         [4, 5],
         [5, 6],
         [6, 7],
         [7, 8],
         [8, 9],
         [9, 10],
         [10, 11],
         [11, 12],
         [12, 1],
         ]

plane = [[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'meshconfig': {
            'mesh': 'quad4',   #quad4
            'sizeelement': 20,
            # 'extrude': 20,
            'meshmap': {'on': True,
                        'edge':'all', #'all'
                        # "numbernodes": [50],
            }
            # 'reordermesh': True,
            }
    },

    "ELEMENT": {
        'TYPE': 'structplane',
        'SHAPE': 'quad4',
        # 'INTGAUSS': 4,
    },

    "MATERIAL": {
        "MAT": 'planestress',
        "TYPE": 'isotropic',
        "PROPMAT": [mat],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_basic_3', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)