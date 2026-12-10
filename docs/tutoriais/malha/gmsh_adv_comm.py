'''
Geração da malha com gmsh/ criação de curvas e furos e áreas compostas

Necessario instalação prévia do gmsh (não nativo do myfempy)

'''

# Imports

from myfempy import newAnalysis
from myfempy import SteadyStateLinearIterative

fea = newAnalysis(SteadyStateLinearIterative)

# Definição do material, geometria 

mat1 = {
    "NAME": "mat1",
    }

mat2 = {
    "NAME": "mat2",
    }

mat3 = {
    "NAME": "mat3",
    }

mat4 = {
    "NAME": "mat4",
    }

geo = {
    "NAME": "geometria",
    "THICKN": 1.0
    }

# 1/4 de placa com furo central (dia. 100 mm) estado plano (malha quad 4) 200 x 200 mm

points = [
    [100, 0, 0],
    [100, 100, 0],
    [0, 100, 0],
]
         
circle = [[50, [0, 0, 0], ['0', 'Pi/2']]]

lines = [[1, 2],
         [2, 3],
         [3, 5],
         [4, 1],
         ]

plane = [[1, 2, 3, 4, 5]]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'circle': circle,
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
        "PROPMAT": [mat1],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_1', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)

# Placa completa multiplos furos (dia. 10, 10, 30 mm) estado plano (malha quad 4) 200 x 200 mm

points = [
    [0, 0, 0],
    [200, 0, 0],
    [200, 200, 0],
    [0, 200, 0],
]
         

lines = [[1, 2], # line 1
         [2, 3], # line 2
         [3, 4], # line 3
         [4, 1], # line 4
         ]

circle = [[30, [150, 100, 0], ['0', '2*Pi']], # line 5
        [10, [30, 150, 0], ['0', '2*Pi']],  # line 6
        [10, [30, 50, 0], ['0', '2*Pi']],   # line 7
        ]
         
plane = [[1, 2, 3, 4],
        [-5],
        [-6],
        [-7],
        [5],
        [6],
        [7]
        ]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'circle': circle,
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
        "PROPMAT": [mat1,mat2,mat3,mat4],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo,geo,geo,geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_2', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)

# Placa completa furo quadrado central (dia. 50 mm) estado plano (malha quad 4) 200 x 200 mm

points = [
    [0, 0, 0],
    [200, 0, 0],
    [200, 100, 0],
    [0, 100, 0],
    [75, 25, 0],
    [125, 25, 0],
    [125, 75, 0],
    [75, 75, 0],
    ]
         

lines = [[1, 2], # line 1
         [2, 3], # line 2
         [3, 4], # line 3
         [4, 1], # line 4
         [5, 6], # line 5
         [6, 7], # line 6
         [7, 8], # line 7
         [8, 5], # line 8
         ]

         
plane = [[1, 2, 3, 4],
        [-5, -6, -7, -8],
        # [5, 6, 7, 8]
        ]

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
        "PROPMAT": [mat1],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_3', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)

# Duas Placa composta estado plano (malha quad 4) 200 x 200 mm

points = [
    [0, 0, 0],     # point 1
    [100, 0, 0],   # point 2
    [100, 100, 0], # point 3
    [0, 100, 0],   # point 4
    [200, 0, 0],   # point 5
    [200, 100, 0], # point 6
    ]
         

lines = [[1, 2], # line 1
         [2, 3], # line 2
         [3, 4], # line 3
         [4, 1], # line 4
         [2, 5], # line 5
         [5, 6], # line 6
         [6, 3], # line 7
         ]

         
plane = [[1, 2, 3, 4], # plane 1
        [5, 6, 7, 2],  # plane 2
        ]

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
        "PROPMAT": [mat1,mat2],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo,geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_4', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)


# Duas Placa composta com furo em 0,0,0 (dia. 50 mm) estado plano (malha quad 4) 200 x 200 mm

points = [
    [100, 0, 0],   # point 1
    [100, 100, 0], # point 2
    [0, 100, 0],   # point 3
    [200, 0, 0],   # point 4
    [200, 100, 0], # point 5
    ]
         

lines = [
    [6, 1], # line 1
    [1, 2], # line 2
    [2, 3], # line 3
    [3, 7], # line 4
    [1, 4], # line 5
    [4, 5], # line 6
    [5, 2], # line 7
    ]   

circle = [[50, [0, 0, 0], ['0', 'Pi/2']], # line 8
        ]
         
plane = [[1, 2, 3, 4, 8], # plane 1
        [5, 6, 7, 2],  # plane 2
        ]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'circle': circle,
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
        "PROPMAT": [mat1,mat2],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo,geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_5', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)


# disco (dia. 200 mm) com furo central (dia. 100 mm) estado plano (malha quad 4)

points = [
    # [100, 0, 0],
    # [100, 100, 0],
    # [0, 100, 0],
]
         
lines = [
    # [1, 2],
    # [2, 3],
    # [3, 5],
    # [4, 1],
         ]

circle = [[200, [0, 0, 0], ['0', '2*Pi']],[100, [0, 0, 0], ['0', '2*Pi']]]

plane = [[1],[-2]]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'circle': circle,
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
        "PROPMAT": [mat1],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_6', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)


# 1/4 de placa com bara no furo central (dia. 100 mm) estado plano (malha quad 4) 200 x 200 mm

points = [
    [100, 0, 0],
    [100, 100, 0],
    [0, 100, 0],
    [0, 0, 0],
]
         
lines = [[1, 2],
         [2, 3],
         [3, 6],
         [5, 1],
         [4, 5],
         [6, 4],
         ]

circle = [[50, [0, 0, 0], ['0', 'Pi/2']]]

plane = [[1, 2, 3, 4, 7],[5, 6, 7]]


modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'circle': circle,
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
        "PROPMAT": [mat1,mat2],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo,geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_7', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)


#-----------------------------------------------------

# 1/4 de placa com furo central (dia. 100 mm) estado plano (malha quad 4) 200 x 200 mm malha mapeada

points = [
    [100, 0, 0],
    [100, 100, 0],
    [0, 100, 0],
]
         
lines = [[1, 2], # 1
         [2, 3], # 2
         [3, 7], # 3
         [4, 1], # 4
         [2, 5], # 5
         ]

circle = [[50, [0, 0, 0], ['0', 'Pi/4']],    # 6
        [50, [0, 0, 0], ['Pi/4', 'Pi/2']]] # 7

plane = [[1, 5, 6, 4],
         [5, 2, 3, 7]]

modeldata = {
   "MESH": {
        'TYPE': 'gmsh',
        'filename': 'gmsh_basic',
        'pointlist': points,
        'linelist': lines,
        'planelist': plane,
        'circle': circle,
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
        "PROPMAT": [mat1,mat2],
    },
    
    "GEOMETRY": {
        "GEO": 'thickness',
        "PROPGEO": [geo,geo],
    },
}
fea.Model(modeldata)

previewset = {'RENDER': {'filename': 'tutorial_gmsh_adv_8', 'show': True, 'scale': 4, 'savepng': True, 'lines': True,
                         'plottags': {'line': True}
                         },
            #   'LABELS': {'show': True, 'lines': True, 'scale': 1},
              }
fea.PreviewAnalysis(previewset)
