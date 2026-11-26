# 2D truss finite element solver (Python)

Coursework project for *Mechanics and Computational Modelling*, BSc in Biomedical Engineering, Instituto Superior Técnico, 2026/27. Group of 3 students. Code comments and output are in Portuguese.

The program reads a plane truss from a text file, assembles the global stiffness matrix and solves for nodal displacements, support reactions and the stress in each bar. It can also find the extra force needed at one node to reach a given displacement.

## The structure

Five nodes and eight European oak bars (E = 12.95 GPa, 10 mm × 14 mm section), pinned at nodes 1 and 4. A load of 3 kN acts downwards at node 2 and a load of 2 kN acts at node 5, at 60°. With 10 degrees of freedom and 12 unknown forces, the truss is statically indeterminate to degree 2, so the bar stiffness has to be taken into account.

The second part asks for the vertical force at node 3 that makes it move down exactly 2 mm.

## Results

| | Value |
|---|---|
| Largest displacement | 4.90 mm, at node 5 |
| Most loaded bar | bar 4, −24.02 MPa (compression) |
| Bar with no force | bar 3, between the two supports |
| Force for a 2 mm displacement at node 3 | Q = 939.53 N, upwards |

- Displacements, reactions and stresses matched a model of the same truss in Abaqus to within 0.001 %.
- The program checks equilibrium at the end (sums of forces and moments are about 1e-12).
- Q is checked a second way, by imposing the 2 mm as a boundary condition and reading the reaction at that node.
- In Abaqus the two diagonals meet at a node. Running `dados_1_11_6nos.txt`, which adds that node, gives the same results.

![Deformed truss, part 1](figuras/deformada_parte1.png)

## How to run

Needs Python 3 with NumPy and Matplotlib.

```
python programa.py dados_1_11.txt
```

It writes `resultados.txt` and the figures `deformada_parte1.png` and `deformada_parte2.png`. A copy of the output is in `resultados_exemplo.txt`. On a Windows console, set `PYTHONIOENCODING=utf-8` first, otherwise the Greek letters in the output stop the program.

## Input format

The data file is split into blocks: `*MATERIAL`, `*SECCAO`, `*NOS`, `*ELEMENTOS`, `*APOIOS`, `*FORCAS` and an optional `*ALVO` for the target displacement. Lines starting with `#` are comments. See `dados_1_11.txt` for an example.

## Limitations

- Linear elastic material and small displacements, with loads applied only at the nodes.
- Only one target displacement per file.
