'''

Geração da malha manual

'''

import sys
# setting path
sys.path.append('../myfempy')

# Imports

from myfempy import newAnalysis
from myfempy import SteadyStateLinear

fea = newAnalysis(SteadyStateLinear)

# Definição do material, geometria 

mat = {
    'NAME': 'material',
    'EXX': 1000,
    'VXY': 0.3
}

geo = {
    'NAME':'geo',
    'THICKN': 0.1,
}

# Retangulo estado plano (malha quad4) 100 x 100 mm

nodes = [
    [1,     0.00,   0.00,   0.00],
    [2,     100.00, 0.00,   0.00],
    [3,     100.00, 100.00, 0.00],
    [4,     0.00,   100.00, 0.00],   
        ]

conec = [
    [1, 1, 1, 1, 2, 3, 4],
        ]

modeldata = {
    'MESH':{
        'TYPE':'manual',
        'COORD':nodes,
        'INCI':conec
    },

    'ELEMENT':{
        'TYPE':'structplane',
        'SHAPE':'quad4',
    },

    'MATERIAL':{
        'MAT':'planestress',
        'TYPE':'isotropic',
        'PROPMAT':[mat]
    },

    'GEOMETRY':{
        'GEO':'thickness',
        'PROPGEO':[geo]
    }
}

fea.Model(modeldata)

previewset = {
    'RENDER':{
        'filename':'patchtest',
        'show':True,
        'scale':8,
        'savepng':True,
        'lines':True,
        'numb': True
    }
}
fea.PreviewAnalysis(previewset)

# Retangulo estado plano (malha tria3) 50 x 50 mm

nodes = [
    [1,     0.00,   0.00,   0.00],
    [2,     1.00,   0.00,   0.00],
    [3,     2.00,   0.00,   0.00],
    [4,     0.00,   1.00,   0.00],
    [5,     1.00,   1.00,   0.00],
    [6,     2.00,   1.00,   0.00],
    [7,     0.00,   2.00,   0.00],
    [8,     1.00,   2.00,   0.00],    
    [9,     2.00,   2.00,   0.00], 
        ]

conec = [
    [1, 1, 1, 1, 2, 4],
    [2, 1, 1, 2, 5, 4],
    [3, 1, 1, 2, 3, 5],
    [4, 1, 1, 3, 6, 5],
    [5, 1, 1, 4, 5, 7],
    [6, 1, 1, 5, 8, 7],
    [7, 1, 1, 5, 6, 8],
    [8, 1, 1, 6, 9, 8],
        ]

modeldata = {
    'MESH':{
        'TYPE':'manual',
        'COORD':nodes,
        'INCI':conec
    },

    'ELEMENT':{
        'TYPE':'structplane',
        'SHAPE':'tria3',
    },

    'MATERIAL':{
        'MAT':'planestress',
        'TYPE':'isotropic',
        'PROPMAT':[mat]
    },

    'GEOMETRY':{
        'GEO':'thickness',
        'PROPGEO':[geo]
    }
}

fea.Model(modeldata)

fea.PreviewAnalysis(previewset)

# Solido 100 x 100 x 100 mm
nodes = [
    [1, 0, 0, 0],  # Nó 1
    [2, 1, 0, 0],  # Nó 2
    [3, 1, 1, 0],  # Nó 3
    [4, 0, 1, 0],  # Nó 4
    [5, 0, 0, 1],  # Nó 5
    [6, 1, 0, 1],  # Nó 6
    [7, 1, 1, 1],  # Nó 7
    [8, 0, 1, 1]   # Nó 8
]   
conec = [[1, 1, 1, 1, 2, 3, 4, 5, 6, 7, 8]]

modeldata = {
    'MESH':{
        'TYPE':'manual',
        'COORD':nodes,
        'INCI':conec
    },

    "ELEMENT": {
        'TYPE': 'structsolid',
        'SHAPE': 'hexa8',
    },

    "MATERIAL": {
        "MAT": 'solidelastic',
        "TYPE": 'isotropic',
        "PROPMAT": [mat],
    },

    'GEOMETRY':{
        'GEO':'thickness',
        'PROPGEO':[geo]
    }
}

fea.Model(modeldata)

fea.PreviewAnalysis(previewset)