[TOC]

# Static Linear Analysis

# Background

## 0_myfempy_gmsh.py
You can use this code to first test required to check myfempy install
[Relatório de Benchmark (PT-BR PDF)](../benchs/estatico1.pdf)

![Relatório de Benchmark (PT-BR PDF)](../gallery/displ_fixed_beam.png)

```python linenums="1"
--8<-- "../../examples/0_myfempy_gmsh.py"
```

## static_linear_beam3d_LoganBook.py
[Relatório de Benchmark (PT-BR PDF)](../benchs/estatico2.pdf)

![Relatório de Benchmark (PT-BR PDF)](../gallery/static_linear_beam3d_LoganBook.png)

```python linenums="1"
--8<-- "../../examples/static_linear_beam3d_LoganBook.py"
```

## myfempy_nafems_le1.py
[Relatório de Benchmark (PT-BR PDF)](../benchs/estatico3.pdf)
[Extra files download](https://github.com/avgcampos/myfempy/blob/main/examples/myfempy_nafems_le1_meshes.zip)

![Relatório de Benchmark (PT-BR PDF)](../gallery/nafems_test.png)

```python linenums="1"
--8<-- "../../examples/myfempy_nafems_le1.py"
```

## tapered_bar.py
[Relatório de Benchmark (PT-BR PDF)](../benchs/estatico4.pdf)

![Relatório de Benchmark (PT-BR PDF)](../gallery/tapered_bar.png)

```python linenums="1"
--8<-- "../../examples/tapered_bar.py"
```

## stress_concentration.py
[Relatório de Benchmark (PT-BR PDF)](../benchs/estatico5.pdf)

![Relatório de Benchmark (PT-BR PDF)](../gallery/stress_concentration.png)

```python linenums="1"
--8<-- "../../examples/stress_concentration.py"
```

## patchtest_quad4.py
[Relatório de Benchmark (PT-BR PDF)](../benchs/patch_test.pdf)

```python linenums="1"
--8<-- "../../examples/patchtest_quad4.py"
```

## myfempyVSsu2_StaticLinear.py
Analysis to convergence of myfempy solver with [su2](https://su2code.github.io/tutorials/Linear_Elasticity)

Resposta do MYFEMPY
![Relatório de Benchmark (PT-BR PDF)](../gallery/myfempy_su2_test_displ.png)

```python linenums="1"
--8<-- "../../examples/myfempyVSsu2_StaticLinear.py"
```