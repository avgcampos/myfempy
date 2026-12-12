[TOC]

# MYFEMPY USER'S GUIDE

This guide introduces the installation, quick-start workflow, and configuration reference required to set up and run finite element analyses using **MYFEMPY**. Depending on your problem setup, adjustments may be necessary; please refer to the **API documentation**, the [Troubleshooting & FAQ](#troubleshooting--faq) section, or the [Tutorials](#tutorials) at the end of this guide.

---

## Presentation

The *myfempy* project is a finite element solver for multi-physics simulations developed for academic, educational, and research applications. Originating from the author’s doctoral research, it provides an accessible yet extensible computational framework that minimizes the need for advanced prior knowledge of numerical methods while preserving flexibility for expert users.

The solver adopts a **black-box architecture**: you provide structured input dictionaries, the solver validates and executes the numerical routines, and the system exports visualization-ready results along with diagnostic logs.

```mermaid
graph LR
    UserInput --> BLACK-BOX
    BLACK-BOX --> OutputData
```

The analysis workflow is organized into three main stages:

1. **Pre-processing**
   * Configure materials, geometry, finite elements, mesh, loads, and boundary conditions through Python dictionaries (`modeldata` and `physicdata`).
   * Generate or import meshes via **Gmsh** (`.msh2`, `.geo`, or `.step`/`.stp` CAD files), legacy grid generators, or manual node/element arrays.
2. **Processing**
   * Execute finite element assembly and solution routines according to the chosen solver (static, modal, harmonic, transient, thermal, or coupled multi-physics).
3. **Post-processing**
   * Export results as **VTK files** for visualization in **ParaView**, along with optional plots and numerical summary logs.

```mermaid
graph LR
    U[User] --> M[Myfempy-API]
    M --> A[Gmsh]
    A --> B[Myfempy-Core]
    B --> C[ParaView]

    style M fill:#006400, stroke:#333, stroke-width:2px
    style A fill:#ffb31aff, stroke:#333, stroke-width:2px
    style B fill:#006400, stroke:#333, stroke-width:2px
    style C fill:#00008B, stroke:#333, stroke-width:2px
```

To ensure reliable execution, *myfempy* validates inputs through I/O controllers before running the solver core:

```mermaid
graph
  U[InputData] --> B{IO Validation}
  B -->|Valid| C[PreProcess]
  C --> R[SolverCore]
  R --> B
  B --> D[PostProcess]
  B -----> O[Result / SolverLog]
  D -----> O
  B ----->|Invalid| E[ReturnERROR]

  style B fill:#ffb31aff, stroke:#333, stroke-width:2px
  style C fill:#009900ff, stroke:#333, stroke-width:2px
  style R fill:#009900ff, stroke:#333, stroke-width:2px
  style D fill:#009900ff, stroke:#333, stroke-width:2px
  style O fill:#0066ffff, stroke:#333, stroke-width:2px
  style E fill:#ff0000ff, stroke:#333, stroke-width:2px
```

---

## System Requirements & Installation

### Minimum Requirements

* **Operating System:** Windows 10/11, Linux (Ubuntu 20.04+), or macOS
* **Python:** Python 3.11 or higher (64-bit recommended)
* **Core Dependencies:** `numpy`, `scipy`, `matplotlib`, `meshio`, `gmsh` (installed automatically via `pip` or available in your environment)
* **External Tools (Recommended):**
  * [Gmsh](https://gmsh.info/) (for inspecting `.geo` / `.msh2` geometries and meshes)
  * [ParaView](https://www.paraview.org/) (for 3D/2D post-processing of `.vtk` output files)
* **Hardware:** At least 4 GB RAM (8 GB+ recommended for 3D solid meshes)

### Installation

1. **Create and activate a virtual environment (recommended):**

   ```bash
   python -m venv .venv
   # Linux/macOS:
   source .venv/bin/activate
   # Windows (PowerShell):
   .venv\Scripts\Activate.ps1
   ```

2. **Install `myfempy`:**

   ```bash
   pip install myfempy
   ```

   *(If installing from source in a cloned repository, run `pip install -e .` from the project root.)*

3. **Verify the installation:**

   ```bash
   python -c "import myfempy; print(myfempy.__version__)"
   ```

---

## Quick Tutorial

Follow this minimal, self-contained example to run a **2D plane-stress cantilever beam** analysis from start to finish.

### Step 1: Create the Simulation Script

```python linenums="1"
--8<-- "examples/0_myfempy_tutorial_user_guide.py"
```

### Step 2: Run the Analysis

Execute the script in your terminal or IDE (such as VS Code):

```bash
python 0_myfempy_tutorial_user_guide.py
```

### Step 3: Inspect the Outputs

* **Default vs. Custom Output Folder:** If you pass a folder name (`newAnalysis(SteadyStateLinear, 'user_out_folder')`), files are saved there. If omitted, *myfempy* creates a default folder named `out/` (overwriting files with identical names on subsequent runs).
* **Generated Files:**
  * `.vtk` files: Open in **ParaView** to inspect displacement fields, stress contours, and deformed shapes.
  * `.png` images (when `savepng: True`): Quick visual previews of boundary conditions (yellow blocks), loads (green arrows), and result plots.
  * `.log` / text summaries (when `log: True`): Mesh statistics, boundary conditions, and nodal solution vectors.

![](assets/tutorial_preview.png)
![](assets/terminal_screen.png) 
![](assets/tutorial_files_out_path.png) 
![](assets/paraview_screen.png)

A tipical api-log file generated by the myfempy solver:

```text
--8<-- "assets/api-log.log"
```

A tipical report file generated by the myfempy solver:

```text
--8<-- "assets/tutorial_solver-log.txt"
```

---

## How It Works & Task-Oriented Workflows

The *myfempy* framework follows an object-oriented architecture built on the **Bridge design pattern**, separating the user-facing API from the underlying numerical implementations.

```mermaid
graph LR
    User --> API
    API --> Model
    API --> Physics
    API --> Solve
    API --> PostProcess
    API --> PreviewAnalysis

    Model --> Element
    Model --> Shape
    Model --> Mesh
    Model --> Material
    Model --> Geometry

    Physics --> Loads
    Physics --> BoundCond
    Physics --> Coupling

    PostProcess --> Results

    Solve --> Assembler
    Solve --> Solver
```

### Standard 5-Step Workflow

Every *myfempy* script follows the same execution order:

1. **Select a Solver & Initialize:** Instantiate `fea = newAnalysis(SolverClass, output_dir)`.
2. **Build the Model (`fea.Model(modeldata)`):** Define `MATERIAL`, `GEOMETRY`, `ELEMENT`, and `MESH`.
   * *Validation Rule:* Ensure your `ELEMENT["TYPE"]` matches `MATERIAL["MAT"]` and `GEOMETRY["GEO"]` (e.g., `structsolid` requires `solidelastic` + `solid`).
3. **Apply Physics (`fea.Physic(physicdata)`):** Set `DOMAIN`, `BOUNDCOND`, and `LOAD` (plus optional `COUPLING`).
   * *Validation Rule:* Every structural model must have sufficient `BOUNDCOND` constraints to prevent rigid-body motion; otherwise, the stiffness matrix will be singular.
4. **Verify Setup (`fea.PreviewAnalysis(previewset)`) *(Recommended)*:** Plot the mesh, tags, loads, and constraints before solving large models.
5. **Solve & Post-Process (`fea.Solve` $\rightarrow$ `fea.PostProcess`):** Compute the solution and export `.vtk` files, plots, and Python arrays.

---

## Pre-Process Reference

### Set New Analysis and Solvers

```python
from myfempy import newAnalysis
from myfempy import SteadyStateLinear  # Replace with desired solver class

# Optional second argument sets the output folder (defaults to 'out')
fea = newAnalysis(SteadyStateLinear, "out")
```

#### Available Solvers

```python
# Standard Solver Options
"SteadyStateLinear"                     # Static Linear Solver
"SteadyStateLinearIterative"            # Static Linear Iterative Solver
"DynamicEigenLinear"                    # Modal / Eigenvalue Linear Solver
"DynamicHarmonicResponseLinear"         # Forced Harmonic Response Linear Solver
"DynamicModeSuperposition"              # Mode Superposition Dynamic Solver
"DynamicTimeIntegrationNewmarkImplicit" # Transient Newmark Implicit Solver
"DynamicTimeIntegrationEulerImplicit"   # Transient Euler Implicit Solver
```

*Note: See [Table 3 - Solvers List](#table-3-solvers-list) for mandatory and optional solver parameters.*

---

### Model Configuration (`modeldata`)

```python
modeldata = dict()
```

#### 1. Material (`modeldata["MATERIAL"]`)

```python
modeldata["MATERIAL"] = dict()

# ------------------------------------------------------------------------------
# Material Formulation (Mandatory)
# ------------------------------------------------------------------------------
"MAT": str()
    # Options:
    'null'                          # Null material
    'uniaxialstress'                # Axial (rod, beams, etc.) behavior
    'planestress'                   # Plane stress 2D behavior
    'planestrain'                   # Plane strain 2D behavior
    'solidelastic'                  # Solid 3D elastic behavior
    'heatplane'                     # Plane 2D thermal behavior
    'heatsolid'                     # Solid 3D thermal behavior
    # [dev] 'fluid'

# ------------------------------------------------------------------------------
# Material Constitutive Behavior (Mandatory)
# ------------------------------------------------------------------------------
"TYPE": str()
    # Options:
    'isotropic'                     # Isotropic material
    'usermaterial'                  # Custom user-defined material class

# ------------------------------------------------------------------------------
# Material Properties List (Mandatory - 1 dict per material ID)
# ------------------------------------------------------------------------------
"PROPMAT": list[mat_set_1:dict(), ..., mat_set_n:dict()]
    # General Options:
    "NAME": str()                   # Material label

    # Isotropic Structural Parameters:
    "EXX": float()                  # Young's modulus in X direction
    "VXY": float()                  # Poisson's ratio in XY plane
    "GXY": float()                  # Shear modulus (optional if isotropic)
    "RHO": float()                  # Mass density (required for dynamic/bodyforce)

    # Anisotropic / Orthotropic Parameters:
    "EYY": float()
    "VYZ": float()
    "GYZ": float()
    "EZZ": float()
    "VZX": float()
    "GZX": float()

    # Thermal Parameters:
    "KXX": float()                  # Thermal conductivity in X direction
    "KYY": float()                  # Thermal conductivity in Y direction
    "KZZ": float()                  # Thermal conductivity in Z direction
    "SHC": float()                  # Specific Heat Capacity
    "CTE": float()                  # Coefficient of Thermal Expansion

    # [dev] Fluid Parameters:
    "VIS": float()                  # Dynamic viscosity
    "RHO": float()                  # Fluid density

    # Lumped Model Parameters:
    "STIFK": float()                # Axial spring stiffness K
    "STIFT": float()                # String tension stiffness T
    "STIFR": float()                # Torsion spring stiffness R
    "MASS": float()                 # Lumped mass value

# ------------------------------------------------------------------------------
# [adv] User-Defined Material Class (Required only when TYPE == 'usermaterial')
# ------------------------------------------------------------------------------
"CLASS": class()                    # Subclass of a myfempy material base class
```

<details> <summary><strong>Click to expand: User-Defined Orthotropic Material Class Example</strong></summary>

```python
from myfempy import PlaneStress
import numpy as np

class UserNewMaterial(PlaneStress):
    def __init__(self):
        super().__init__()

    def getMaterialSet():
        return {
            "mat": "planestress",
            "type": "orthotropic",
        }

    def getElasticTensor(tabmat, inci, element_number, a=None, b=None):
        mat_idx = int(inci[element_number, 2]) - 1
        EXX = tabmat[mat_idx]["EXX"]
        EYY = tabmat[mat_idx]["EYY"]
        VXY = tabmat[mat_idx]["VXY"]
        VYZ = tabmat[mat_idx]["VYZ"]

        denom = 1.0 - VXY * VYZ
        D = np.zeros((3, 3), dtype=np.float64)
        D[0, 0] = EXX / denom
        D[0, 1] = (VYZ * EXX) / denom
        D[1, 0] = (VXY * EYY) / denom
        D[1, 1] = EYY / denom
        D[2, 2] = (EXX * EYY) / (EXX + EYY + 2.0 * EYY * VXY)
        return D

    def getFailureCriteria(stress):
        return super().getFailureCriteria()
```

</details>

*Note: See [Table 4 - Material List](#table-4-material-list) and [Table 5 - Consistent Units](#table-5-consistent-units).*

#### 2. Geometry (`modeldata["GEOMETRY"]`)

```python
modeldata["GEOMETRY"] = dict()

# ------------------------------------------------------------------------------
# Geometry Type (Mandatory)
# ------------------------------------------------------------------------------
"GEO": str()
    # Options:
    'solid'                         # Solid 3D geometry
    'thickness'                     # Plane 2D geometries (plane stress, plane strain, heatplane)
    'frame'                         # 1D rods, beams, and frames

# ------------------------------------------------------------------------------
# Beam Cross-Section Type (Required when GEO == 'frame')
# ------------------------------------------------------------------------------
"SECTION": str()
    # Options:
    'rectangle'
    'rectangle_tube'
    'circle'
    'circle_tube'
    'isection'
    'tsection'
    'csection'
    'lsection'
    'userdefined'

# ------------------------------------------------------------------------------
# Geometry Properties List (Mandatory - 1 dict per geometry ID)
# ------------------------------------------------------------------------------
"PROPGEO": list[geo_set_1:dict(), ..., geo_set_n:dict()]
    "NAME": str()                   # Geometry label

    # Plane / Plate Parameter:
    "THICKN": float()               # Thickness (required for GEO == 'thickness')

    # User-Defined Cross-Section Properties (when SECTION == 'userdefined'):
    "AREACS": float()               # Cross-sectional area
    "INERXX": float()               # Torsional / X inertia
    "INERYY": float()               # Bending inertia about Y
    "INERZZ": float()               # Bending inertia about Z

    # Standard Section Dimensions:
    "DIM": {
        "b": float(),               # Width
        "h": float(),               # Height
        "t": float(),               # Web/wall thickness
        "d": float()                # Flange thickness / diameter
    }

    # Optional Center of Gravity / Extreme Fiber Coordinates:
    "CG": {
        "y_max": float(),
        "y_min": float(),
        "z_max": float(),
        "z_min": float(),
        "r_max": float()
    }
```

*Note: See [Cross Section Dimensions](#cross-section-dimensions).*

#### 3. Element (`modeldata["ELEMENT"]`)

```python
modeldata["ELEMENT"] = dict()

# ------------------------------------------------------------------------------
# Finite Element Formulation (Mandatory)
# ------------------------------------------------------------------------------
"TYPE": str()
    # Options:
    'structbeam'                    # 1D Structural Beam
    'structplane'                   # 2D Structural Plane
    'structsolid'                   # 3D Structural Solid
    'heatplane'                     # 2D Plane Heat Transfer
    'heatsolid'                     # 3D Solid Heat Transfer
    # [dev] 'structplate', 'fluid2d', 'fluid3d'

# ------------------------------------------------------------------------------
# Element Interpolation Shape (Mandatory)
# ------------------------------------------------------------------------------
"SHAPE": str()
    # Options:
    'line2'                         # Line 2-Node (linear)
    'line3'                         # Line 3-Node (quadratic)
    'tria3'                         # Triangular 3-Node (linear)
    'tria6'                         # Triangular 6-Node (quadratic)
    'quad4'                         # Quadrilateral 4-Node (linear)
    'quad8'                         # Quadrilateral 8-Node (quadratic)
    'hexa8'                         # Hexahedron 8-Node (linear)
    'tetr4'                         # Tetrahedron 4-Node (linear)
    'usershape'                     # User-Defined Shape

# Optional Numerical Integration Parameter
"INTGAUSS": int()                   # Number of Gauss integration points (see Table 2)
```

*Note: See [Table 1 - Elements List](#table-1-elements-list) and [Table 2 - Shape (Mesh) List](#table-2-shape-mesh-list).*

#### 4. Mesh (`modeldata["MESH"]`)

Choose **one** of the three mesh generation modes below:

##### Option A: Manual Mesh (`'TYPE': 'manual'`)

```python
modeldata["MESH"] = {
    "TYPE": "manual",
    # 1-based node numbering: [node_id, x, y, z]
    "COORD": [
        [1, 0.0, 0.0, 0.0],
        [2, 1.0, 0.0, 0.0],
        [3, 0.0, 1.0, 0.0],
    ],
    # 1-based element connectivity: [elem_id, mat_id, geo_id, node_1, ..., node_n]
    "INCI": [
        [1, 1, 1, 1, 2, 3],
    ],
}
```

##### Option B: Legacy Rectangular Grid (`'TYPE': 'legacy'`)

*Rule:* Compatible **only** with `line2`, `tria3`, and `quad4` shapes on rectangular 2D/1D domains.

```python
modeldata["MESH"] = {
    "TYPE": "legacy",
    "LX": float(),                  # Domain length in X direction
    "LY": float(),                  # Domain length in Y direction
    "NX": int(),                    # Number of elements in X direction
    "NY": int(),                    # Number of elements in Y direction
}
```

##### Option C: Gmsh Integration (`'TYPE': 'gmsh'`) `[adv]`

![](assets/gmsh_mesh_config.png)

```python
modeldata["MESH"] = {
    "TYPE": "gmsh",

    # --- Mode C1: Import an existing Gmsh v2 mesh (.msh2 only) ---
    "meshimport": {
        "object": "mesh_file.msh2"
    },

    # --- Mode C2: Import an external CAD file (.step / .stp only) ---
    "cadimport": {
        "object": "cad_model.step"
    },

    # --- Mode C3: Build geometry programmatically via internal .geo generator ---
    "filename": "my_model",         # Output prefix for generated .geo and .msh2 files
    "pointlist": [                  # [x, y, z] coordinates (1-based indexing)
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 20.0, 0.0],
        [0.0, 20.0, 0.0],
    ],
    "linelist": [                   # [point_start, point_end] (counterclockwise)
        [1, 2],
        [2, 3],
        [3, 4],
        [4, 1],
    ],
    "circle": [                     # [Radius, [CX, CY, CZ], [AngleStart_rad, AngleEnd_rad]]
        # Example: [30.0, [100.0, 100.0, 0.0], ["0", "2*Pi"]]
    ],
    "arc": [                        # [point_start, point_center_or_mid, point_end]
        # Example: [5, 7, 4]
    ],
    # Note: Circles have priority numbering over arcs.
    # Use a negative line/loop ID (e.g., [-5]) to subtract a hole from a plane.
    "planelist": [
        [1, 2, 3, 4],
    ],

    # --- Mesh Controls (Mandatory for Gmsh) ---
    "meshconfig": {
        "mesh": str(),              # !!! Mandatory !!! Must match ELEMENT["SHAPE"] (see Table 2)
        "sizeelement": float(),     # Target maximum element size
        "numbernodes": int(),       # Nodes per line (only for 'line2'/'line3')
        "extrude": float(),         # Extrusion thickness in +Z direction (2D -> 3D)
        "meshmap": {                # Structured/transfinite mesh mapping
            "on": False,            # True / False
            "edge": "all",          # 'all' or list of edge tag lists, e.g. [[1, 2], [3, 4]]
            "numbernodes": [10, 10] # Number of nodes along mapped edges
        },
        # [adv] Reorder nodes spatially (Z-Y-X) for bandwidth optimization.
        # Note: Incompatible with 'meshmap': True.
        "reordermesh": False,
    },
}

# Finalize model creation
fea.Model(modeldata)
```

---

### Physics Configuration (`physicdata`)

```python
physicdata = dict()
physicdata["PHYSIC"] = dict()
```

#### 1. Physical Domain

```python
physicdata["PHYSIC"]["DOMAIN"] = "structural"  # Options: 'structural', 'thermal', [dev] 'fluid'
```

#### 2. Loads (`physicdata["PHYSIC"]["LOAD"]`)

Provide a list of load dictionaries. You can locate target entities in **three ways**:

1. **Coordinate Seekers (`LOC`):** Match nodes/edges/surfaces by spatial coordinates. Use `999` as a wildcard along axes that span an edge or surface (e.g., `'DIR': 'edgex'`, `'LOC': {'x': 999, 'y': 0.0, 'z': 0.0}`).
2. **Gmsh Tag Seekers (`TAG`):** Match geometric entities by their Gmsh ID (`'DIR': 'point' | 'edge' | 'surf'`, `'TAG': int`).
3. **Direct Mesh Node IDs (`MESHNODE`):** Provide 1-based node indices directly (`'MESHNODE': [1, 2, 3]`). *Tip:* In ParaView, node IDs are 0-based, so add `+1` (`node_paraview + 1`).

```python
physicdata["PHYSIC"]["LOAD"] = [
    {
        "TYPE": str(),              # Load distribution type:
                                    # Structural: 'forcenode', 'forceedge', 'forcesurf', 'forcebeam'
                                    # [adv] Structural: 'bodyforce', 'strainzero'
                                    # Thermal: 'heatfluxedge', 'heatfluxsurf',
                                    #          'convectionedge', 'convectionsurf', 'heatgeneration'

        "DOF": str(),               # Degree of freedom / direction:
                                    # Force/Moment: 'fx', 'fy', 'fz', 'pressure', 'tx', 'ty', 'tz'
                                    # Lumped: 'masspoint', 'spring2ground', 'damper2ground'

        # --- Selection Method 1: Coordinate Seeker ---
        "DIR": str(),               # 'node', 'lengthx', 'lengthy', 'lengthz',
                                    # 'edgex', 'edgey', 'edgez', 'surfxy', 'surfyz', 'surfzx'
        "LOC": {"x": float(), "y": float(), "z": float()},

        # --- Selection Method 2: Gmsh Tag Seeker ---
        # "DIR": str(),             # 'point', 'edge', 'surf'
        # "TAG": int(),

        # --- Selection Method 3: Direct Node List ---
        # "MESHNODE": list[int()],

        "VAL": list[float()],       # Load magnitude(s) per load step (+/- indicates sign)
    }
]
```

*Note: See [Axis Directions](#axis-directions).*

#### 3. Boundary Conditions (`physicdata["PHYSIC"]["BOUNDCOND"]`)

```python
physicdata["PHYSIC"]["BOUNDCOND"] = [
    {
        "TYPE": str(),              # Constraint type:
                                    # Structural: 'fixed' (u = 0), 'displ' (prescribed u != 0)
                                    # [adv] Periodic: 'cycsym', 'bloch'
                                    # Thermal: 'insulated', 'temperature'

        "DOF": str(),               # Constrained DOF:
                                    # 'ux', 'uy', 'uz', 'rx', 'ry', 'rz', 'full'

        # --- Selection Method 1: Coordinate Seeker ---
        "DIR": str(),               # 'node', 'edgex', 'edgey', 'edgez', 'surfxy', 'surfyz', 'surfzx'
        "LOC": {"x": float(), "y": float(), "z": float()},

        # --- Selection Method 2: Gmsh Tag Seeker ---
        # "DIR": str(),             # 'point', 'edge', 'surf'
        # "TAG": int(),

        # --- Selection Method 3: Direct Node List ---
        # "MESHNODE": list[int()],

        "VAL": list[float()],       # Prescribed value(s) per step (required for 'displ' / 'temperature')
    }
]
```

#### 4. Multi-Physics Coupling (`physicdata["COUPLING"]`)

```python
physicdata["COUPLING"] = {
    "TYPE": "thermal-stress",       # Options: 'thermal-stress', [dev] 'fluidflow-load'
    "POST": [PostProcessData],      # Output dictionary returned by fea.PostProcess() of step 1
}

# Finalize physics setup
fea.Physic(physicdata)
```

```text
  [Simulation 1: Thermal]   --->   PostProcessData [1]
                                           |
                                           v
  [Simulation 2: Structural] <---  COUPLING["POST"]  --->  PostProcessData [2]
```

---

## Preview Analysis (`fea.PreviewAnalysis`)

Inspect the mesh, entity tags, cross-sections, boundary conditions (yellow blocks), and loads (green arrows) before launching the solver:

```python
previewset = {
    "RENDER": {
        "filename": "model_preview",
        "show": True,               # Open interactive window (True / False)
        "scale": 1,                 # Symbol scale factor
        "savepng": True,            # Save image to output folder (True / False)
        "lines": True,              # Render mesh wireframe edges (True / False)
        "plottags": {
            "point": True,          # Display Gmsh point IDs
            "line": True,           # Display Gmsh line/edge IDs
            "surf": True,           # Display Gmsh surface IDs
        },
        "cs": True,                 # Render 3D beam cross-section profiles
    },
}
fea.PreviewAnalysis(previewset)
```

---

## Solver Configuration (`fea.Solve`)

```python
solverset = {
    "STEPSET": {
        "start": 0.0,               # Initial time or frequency step
        "end": 1.0,                 # Final time or frequency step
        "step": 1,                  # Number of steps (or step increment for dynamic solvers)
        "modeEnd": 6,               # Number of vibration modes (modal/superposition solvers)
    },
    "STOL": 1e-6,                   # Convergence tolerance (iterative solvers)
    "MAXITE": 1000,                 # Maximum iterations (iterative solvers)
    "DAMP": 0.02,                   # Structural damping ratio (dynamic solvers)
    "RFSC": False,                  # Residual factor & static compensation (DynamicModeSuperposition)
    "RHOH": False,                  # Homogenized average density rho (HomogenizationPlane)

    # [adv] Irreducible Brillouin Zone wave-vector path (PhononicCrystalInPlane)
    "IBZRANGE": np.array([
        [0.0, 0.0],                 # O
        [np.pi, 0.0],               # A
        [np.pi, np.pi],             # B
        [0.0, 0.0],                 # O
    ]),
}
solverdata = fea.Solve(solverset)
```

*Note: See [Solver Notes](#solver-notes) for detailed parameter definitions.*

---

## Post-Process Configuration (`fea.PostProcess`)

```python
postprocset = {
    "SOLVERDATA": solverdata,
    "COMPUTE": {
        "structural": {
            "displ": True,          # Nodal displacements
            "stress": True,         # Elemental/nodal stresses
            "modes": False,         # Eigenmodes (modal solvers only)
        },
        "thermal": {
            "temp": False,          # Nodal temperatures
            "heatflux": False,      # Thermal heat flux vectors
        },
        # [dev] "fluid": {}
    },
    "POSTSET": {
        "show": False,              # Display interactive plot window
        "filename": "results",      # Base name for exported VTK/PNG files
        "savepng": True,            # Save static result PNG
    },
    "OUTPUT": {
        "log": True,                # Write text log file to output folder
        "get": {                    # Keys to return inside PostProcessData dictionary
            "nelem": True,          # Total number of elements
            "nnode": True,          # Total number of nodes
            "inci": True,           # Element connectivity table
            "coord": True,          # Nodal coordinate table
            "tabmat": True,         # Material property table
            "tabgeo": True,         # Geometry property table
            "bc_list": True,        # Applied boundary conditions list
            "lo_list": True,        # Applied loads list
            "u_list": True,         # Solution vector list
            "numpy_decimals": 8,    # Decimal precision for log formatting
        },
    },
}
PostProcessData = fea.PostProcess(postprocset)
```

---

## Tutorials

The tutorials below demonstrate complete modeling and simulation workflows across different physics and meshing strategies.

> **Version Note:** Some repository examples (`docs/tutorials/...`) may reflect earlier API conventions. Always cross-check dictionary keys against the [Pre-Process Reference](#pre-process-reference) above or the repository's `examples/` directory for the latest release.

### Mesh Generation Tutorials

* **Manual Mesh:** `docs/tutorials/mesh/manual_mesh_gen.py`
* **Legacy Grid Mesh:** `docs/tutorials/mesh/legacy_mesh_gen.py`
* **Gmsh Basic 2D Geometry:** `docs/tutorials/mesh/gmsh_basic_comm.py`
* **Gmsh Advanced (Arcs, Circles, Holes):** `docs/tutorials/mesh/gmsh_adv_comm.py`
* **Gmsh 3D Solids & Extrusions:** `docs/tutorials/mesh/gmsh_solid_comm.py`
* **Gmsh Importing CAD Models (`.step`/`.stp`):** `docs/tutorials/mesh/gmsh_cad_comm.py`
* **Gmsh Importing External Meshes (`.msh2`):** `docs/tutorials/mesh/gmsh_msh2_comm.py`

### Simulation Tutorials

* **Structural Static (2D/1D):** `docs/tutorials/analysis/set_structural_model.py`
* **Structural Static Solid (Gmsh API):** `docs/tutorials/analysis/set_gmsh_api_model.py`
* **Structural Vibration (Modal & Harmonic):** `docs/tutorials/analysis/vibration_struct.py`
* **Steady-State Heat Transfer:** `docs/tutorials/analysis/set_heat_model.py`
* **Thermo-Mechanical Coupling:** `docs/tutorials/analysis/tmc.py`

### Custom Material Tutorial

* **User-Defined Orthotropic Elastic Material:** `docs/tutorials/material/set_user_material.py`

---

## Appendix

### Axis Directions

```text
           |
           [Y]
           |            P1 -- principal plane
           |            P2 -- secondary plane
           |___edgey___
          /|           |
         / |     P1    |
        /  |   surfxy  |edgex
       /   |           |
      /surf|___________|_____________[X]___
     | yz  /           /
     |    /     P2    /
     |   /   surfzx  /edgez
     |  /           /
     | /           /
     |/___________/
     /
    [Z]
   /
```

### Cross Section Dimensions

[myfempy Geometric Cross-Section Libraries](assets/cross_sections_set.svg)

```text
                      :
                     [Y]
                      :
   ___       _________:_________
    |       |_______  :  _______|
    |               | : |
    |            -->| : |<-------------(t)
    |               | : |
    |               | : |
    |               | : |
   (h)              |(CG)..........[Z]..
    |               | : |
    |               | : |
    |               | : |
    |               | : |
    |        _______| : |_______    ___
   _|_      |___________________|   _|_ (d)

            |--------(b)--------|
```

### Table 1 - Elements List

| Element | ID | Description |
| :--- | :--- | :--- |
| `structbeam` | 16 | Beam Structural Element (1D space, 6 DOFs/node: $u_x, u_y, u_z, r_x, r_y, r_z$) |
| `structplane` | 22 | Plane Structural Element (2D space, 2 DOFs/node: $u_x, u_y$) |
| `structsolid` | 33 | Solid Structural Element (3D space, 3 DOFs/node: $u_x, u_y, u_z$) |
| `heatplane` | 21 | Plane Heat Element (2D space, 1 DOF/node: $T$) |
| `heatsolid` | 31 | Solid Heat Element (3D space, 1 DOF/node: $T$) |
| `springMass` | 31 | Lumped Block (Spring-Mass) + String (XY, ZX Plane) + Torsion Spring (3D space, 4 DOFs/node) |

### Table 2 - Shape (Mesh) List

| Shape (`mesh`) | ID | Description | Available `INTGAUSS` Options |
| :--- | :--- | :--- | :--- |
| `line2` | 21 | Line 2-Node Shape (2 nodes, 1st-order linear) | 1 / 2 / 4 / 8 |
| `line3` | 32 | Line 3-Node Shape (3 nodes, 2nd-order quadratic) | 1 / 2 / 4 / 8 |
| `tria3` | 31 | Triangular 3-Node Shape (3 nodes, 1st-order linear) | 1 / 3 / 7 |
| `tria6` | 62 | Triangular 6-Node Shape (6 nodes, 2nd-order quadratic) | 1 / 3 / 7 |
| `quad4` | 41 | Quadrilateral 4-Node Shape (4 nodes, 1st-order linear) | 1 / 2 / 3 / 4 / 8 / 9 |
| `quad8` | 82 | Quadrilateral 8-Node Shape (8 nodes, 2nd-order quadratic) | 1 / 2 / 3 / 4 / 8 / 9 |
| `hexa8` | 81 | Hexahedron 8-Node Shape (8 nodes, 1st-order linear) | 1 / 2 / 3 / 4 / 8 / 9 |
| `tetr4` | 41 | Tetrahedron 4-Node Shape (4 nodes, 1st-order linear) | 1 / 3 / 5 |

### Table 3 - Solvers List

| Solver Class | Description | Mandatory Components | Optional `solverset` Parameters |
| :--- | :--- | :--- | :--- |
| `SteadyStateLinear` | Static Linear Direct Solver | `Model`, `Assembly: [stiffness, loads]`, `ConstrainsDof: [freedof, constdof]` | `STEPSET: [step]` |
| `SteadyStateLinearIterative` | Static Linear Iterative Solver | `Model`, `Assembly: [stiffness, loads]`, `ConstrainsDof: [freedof, constdof]` | `STEPSET: [step]`, `STOL`, `MAXITE` |
| `DynamicEigenLinear` | Dynamic Eigenvalue (Modal) Linear Solver | `Model`, `Assembly: [stiffness, mass]`, `ConstrainsDof: [freedof]` | `STEPSET: [modeEnd]` |
| `DynamicEigenLinearSimpleSys` | Dynamic Eigenvalue Simple System Solver | `Model`, `Assembly: [stiffness, mass]`, `ConstrainsDof: [freedof]` | — |
| `DynamicHarmonicResponseLinear` | Forced Harmonic Response Steady-State Solver | `Model`, `Assembly: [stiffness, mass, loads]`, `ConstrainsDof: [freedof]` | `STEPSET: [start, end, step]` |
| `DynamicModeSuperposition` | Dynamic Mode Superposition Steady-State Solver | `Model`, `Assembly: [stiffness, mass, loads]`, `ConstrainsDof: [freedof]` | `STEPSET: [start, end, step, modeEnd]`, `DAMP`, `RFSC` |
| `DynamicTimeIntegrationNewmarkImplicit` | Transient Newmark ($\alpha, \delta$) Implicit Solver | `Model`, `Assembly: [stiffness, mass, loads]`, `ConstrainsDof: [freedof]` | `STEPSET: [start, end, step, modeEnd]`, `DAMP`, `ALPHA`, `DELTA` |
| `DynamicTimeIntegrationEulerImplicit` | Transient Euler Implicit 1st-Order Solver | `Model`, `Assembly: [stiffness, mass, loads]`, `ConstrainsDof: [freedof]` | `STEPSET: [start, end, step]` |
| `[adv] StaticLinearCyclicSymm` | Static Linear Cyclic Symmetry Plane Solver | `Model`, `Physic`, `Assembly: [stiffness, loads]`, `ConstrainsDof: [freedof, fixedof]` | `STEPSET: [step]` |
| `[adv] HomogenizationPlaneBCPeriodic` | Asymptotic Homogenization Plane Solver | `Model`, `Assembly: [stiffness, loads]`, `ConstrainsDof: [freedof, fixedof(strain)]` | `STEPSET: [step]`, `RHOH` |
| `[adv] PhononicCrystalPlaneBCPeriodic` | Phononic Crystal Band-Structure Solver | `Model`, `Assembly: [stiffness, mass]`, `ConstrainsDof: [freedof, constdof(bloch)]` | `STEPSET: [step]`, `IBZRANGE` |

#### Solver Notes

* **`Model` / `Physic`:** Core model and physics objects initialized via `fea.Model()` and `fea.Physic()`.
* **`Assembly`:** Dictionary of global finite element matrices/vectors (`stiffness`, `mass`, `loads`, and `bcdirnh` for non-homogeneous Dirichlet boundary conditions).
* **`ConstrainsDof`:** Dictionary tracking free (`freedof`), fixed (`fixeddof`), and constrained (`constdof`) degrees of freedom.
* **`STEPSET`:**
  * `step`: Number of steps (or step size in frequency/time domain)
  * `start` / `end`: Initial and final step values
  * `modeEnd`: Number of vibration modes to extract
* **Solver Controls:**
  * `STOL`: Relative convergence tolerance for iterative solvers
  * `MAXITE`: Maximum number of solver iterations
  * `DAMP`: Modal/viscous damping ratio
  * `RFSC`: Residual factor and static compensation toggle (`bool`)
  * `ALPHA`, `DELTA`: Newmark time-integration parameters
  * `RHOH`: Compute homogenized average density $\rho_H$ (`bool`)
  * `IBZRANGE`: Irreducible Brillouin zone wave-vector path (`numpy.ndarray`)

### Table 4 - Material List

| Material Class | Description |
| :--- | :--- |
| `UniAxialStress` | Uni-Axial Stress Isotropic Material Class |
| `PlaneStress` | Plane Stress Isotropic Material Class |
| `PlaneStrain` | Plane Strain Isotropic Material Class |
| `SolidElastic` | 3D Solid Elastic Isotropic Material Class |
| `HeatPlane` | 2D Plane Heat Transfer Isotropic Material Class |
| `HeatSolid` | 3D Solid Heat Transfer Isotropic Material Class |
| `UserNewMaterial` | User-Defined Constitutive Material API |

### Table 5 - Consistent Units

> **Important:** *myfempy* is unit-agnostic. You must use a self-consistent system of units across geometry, material properties, loads, and boundary conditions.

| Quantity | SI(m) | SI(mm) | Notes |
| --- | --- | --- | --- |
| length | m | mm | Base length unit |
| mass | kg | tonne | Base mass unit (1 tonne = 10^3 kg) |
| time | s | s | Base time unit |
| temperature | °C | °C | Temperature interval compatible with K |
| rotation | rad | rad | Dimensionless angle |
| acceleration/ gravity | m/s^2 | mm/s^2 | Consistent with F = m \* a |
| density | kg/m^3 | tonne/mm^3 | 1 tonne/mm^3 = 10^12 kg/m^3 |
| force | N (kg·m·s^-2) | N (tonne·mm·s^-2) | 1 tonne·mm/s^2 = 1 N |
| moment | N·m | N·mm | Torque / bending moment |
| frequency | Hz (s^-1) | Hz (s^-1) | Avoids equating units to rad/s |
| pressure/ stress | Pa (N/m^2) | MPa (N/mm^2) | 1 N/mm^2 = 1 MPa = 10^6 Pa |
| energy | J (kg·m^2·s^-2) | mJ (tonne·mm^2·s^-2) | 1 tonne·mm^2/s^2 = 1 mJ = 10^-3 J |
| power | W (kg·m^2·s^-3) | mW (tonne·mm^2·s^-3) | 1 mJ/s = 1 mW = 10^-3 W |
| thermal conductivity | W/(m·°C) | mW/(mm·°C) | 1 mW/(mm·°C) = 1 W/(m·°C) |
| specific heat capacity | J/(kg.°C) | J/(kg.°C) | Specific heat or massic heat capacity |
| thermal expansion | (m/m)/°C | (mm/mm)/°C | Linear thermal expansion coefficient |
| heat flux | W/m^2 | mW/mm^2 | Corrected from W/mm^2 to mW/mm^2 |
| dynamic viscosity | Pa·s | MPa·s | 1 N·s/mm^2 = 1 MPa·s = 10^6 Pa·s |

---

## Support, Versioning & Useful Links

### Support & Contributing

* **Bug Reports & Feature Requests:** Open an issue in the official **myfempy** repository with your Python version, OS, minimal script, and `.log` output.
* **Changelog / Release Notes:** Check `CHANGELOG.md` or the GitHub Releases page in the repository for breaking API changes between versions.

### Useful External References

* [Finite Element Method (Wikipedia)](https://en.wikipedia.org/wiki/Finite_element_method)
* [Gaussian Quadrature (Wikipedia)](https://en.wikipedia.org/wiki/Gaussian_quadrature)
* [Euler Method (Wikipedia)](https://en.wikipedia.org/wiki/Euler_method)
* [Newmark-beta Method (Wikipedia)](https://en.wikipedia.org/wiki/Newmark-beta_method)
* [Boundary Value Problem (Wikipedia)](https://en.wikipedia.org/wiki/Boundary_value_problem)
* [International System of Units (SI)](https://en.wikipedia.org/wiki/International_System_of_Units)
* [GMSH Official Documentation](https://gmsh.info/)
* [ParaView Official Documentation](https://www.paraview.org/)
* [FreeCAD](https://www.freecad.org/)
* [Python](https://www.python.org/) | [NumPy](https://numpy.org/) | [SciPy](https://scipy.org/)

### Tag Legends

* **`[adv]`**: Advanced options or external package features (e.g., Gmsh API, periodic/homogenization solvers)
* **`[dev]`**: Experimental features in active development for upcoming releases
* **`[old]`**: Legacy options maintained for backward compatibility