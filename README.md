# Scalable Graph Partitioning for Finite Element Meshes

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/sohamgugale/spectral-mesh-partitioning/blob/main/spectral_mesh_partitioning.ipynb)

**Soham Gugale | Duke University · Computational Mechanics & Scientific Computing**

An experimental study of how graph connectivity, geometry and algorithmic cost affect the decomposition of finite element meshes into balanced computational subdomains.

It is a **serial partitioning benchmark** for scientific computing, not a parallel FEM solver, and has two parts:

- **Version 1, course project:** spectral versus coordinate bisection on a rectangle and a plate with a hole, for MATH 465 (High-Dimensional Data Analysis), Duke, Fall 2026.
- **Version 2, later portfolio extension:** adds L-shape and dumbbell meshes, PCA and METIS, recursive partitioning into up to 16 subdomains, and a runtime study. None of this was part of the course submission.

![Four-algorithm multiway partitions on an L-shaped mesh](figures/v2_multiway_partitions.png)

## Research question

When does the quality of a connectivity-based graph partition justify its computational cost compared with inexpensive geometric approaches and an established multilevel algorithm?

Large finite element simulations are often distributed over processing units. Good domain decomposition balances element workloads, minimizes interfaces between subdomains, and avoids fragmented partitions. These properties can influence communication and solver performance; this project measures their proxies rather than actual distributed simulation runtime.

## Results at a glance

Full benchmark run: **116/116 configurations completed**, covering four geometries (rectangle, plate with circular hole, L-shape, dumbbell), four algorithms, and partition counts of 2, 4, 8 and 16. The scalability study used 1,088 to **101,056 triangles** and eight partitions.

### Overall edge cut

Compared with fixed-axis coordinate bisection over the same 29 cases:

| Method | Median edge-cut reduction ↑ | Fewer / tied / more cut edges | Largest imbalance ↓ | Cases with fragmented parts ↓ |
|---|---:|---:|---:|---:|
| METIS | **27.8%** | 23 / 3 / 3 | 2.957% | 0 |
| Spectral | 23.0% | 23 / 2 / 4 | 0.312% | 0 |
| PCA | 21.3% | 22 / 3 / 4 | 0.312% | 6 |

METIS gives the smallest cuts overall, beating spectral in 22 of 29 cases while allowing up to about 3% imbalance. PCA comes close to spectral at a fraction of the runtime, but fragments more often. Spectral was the only method that combined near-exact balance (sizes differ by at most one element) with connected subdomains in every case.

### Geometry and rotation

On a dumbbell mesh rotated by 60°, spectral bisection cut **4** graph edges, compared with **71** for fixed-axis coordinate bisection (94.4% fewer), **5** for PCA and **5** for METIS. Spectral and PCA had exact element-count balance and connected subdomains; coordinate bisection had two fragmented partitions. This is a specific orientation-sensitive example, not an average performance claim.

![Two-way partitions at 60 degrees](figures/v2_geometry_partitions.png)

### Multiway partitioning

For the 2,904-element L-shaped mesh split into 16 parts:

| Method | Edge cut ↓ | Imbalance ↓ | Fragmented partitions ↓ |
|---|---:|---:|---:|
| Coordinate | 465 | 0.275% | 0 |
| PCA | 255 | 0.275% | 1 |
| Spectral | 247 | 0.275% | 0 |
| METIS | 223 | 1.928% | 0 |

Spectral reduced the cut by 46.9% relative to fixed-axis coordinate bisection in this case, while maintaining best-possible integer balance. METIS obtained a smaller cut with a larger permitted imbalance. All spectral subdomains were connected in this run, but connectivity is not guaranteed by the method.

### Scalability

Largest common test: **101,056 triangular elements, eight partitions**.

| Method | Edge cut ↓ | Imbalance ↓ | Median partitioning time ↓ | Preparation + partitioning ↓ |
|---|---:|---:|---:|---:|
| Coordinate | 1,202 | 0.000% | 0.0106 s | 0.0207 s |
| PCA | 918 | 0.000% | 0.0298 s | 0.0400 s |
| Spectral | 925 | 0.000% | 3.099 s | 3.165 s |
| METIS | 877 | 0.182% | 0.0486 s | 0.1151 s |

This result highlights a genuine trade-off: PCA was cheaper than spectral and produced a slightly smaller edge cut on this rectangular mesh. METIS was about 64× faster than spectral in partitioning time and produced a smaller edge cut, accepting slight imbalance. Spectral demonstrated exact balance and substantially fewer cut edges than fixed-axis bisection, but is not universally preferable.

![Measured runtime scaling](figures/v2_scalability.png)

The timings above are from one recorded Linux CPU environment, with BLAS limited to one thread and median of three repetitions for the largest size. They are implementation- and machine-specific. They are **not** parallel simulation speedups. See [environment metadata](results/environment.json) and [complete results](results/v2_all_benchmarks.csv).

## Methods

Each triangle becomes a vertex of a sparse dual graph; edges join triangles sharing a complete mesh edge. For adjacency matrix W and degree matrix D, the Laplacian is L = D − W. Binary partition labels x in {−1, +1} satisfy xᵀLx = 4 × edge cut. Relaxing the balanced binary problem using the Rayleigh quotient gives the Fiedler vector, corresponding to the second-smallest Laplacian eigenvalue for a connected graph.

| Algorithm | Mechanism | Multiway strategy |
|---|---|---|
| Coordinate | Sort centroid x coordinates | Recursive median splits |
| PCA | Project mean-centered centroids onto the first principal direction | Recursive median splits |
| Spectral | Sparse Laplacian Fiedler vector; median rounding | Recursive induced subgraph splits |
| METIS | Multilevel coarsening, partitioning and refinement | Native k-way partitioning via PyMETIS |

The spectral implementation reconstructs each induced subgraph's degree matrix, uses SciPy's sparse shift-invert eigensolver, and has a deterministic component-aware fallback for disconnected subgraphs. METIS is an external library baseline, not an algorithm implemented from scratch.

## Experiments

- **Version 1 — course project:** rectangle and plate with hole, sparse graph construction, Laplacian energy verification and lower bound, coordinate/spectral bisection, Fiedler field, rotation angle sweep, mesh refinement, sign versus median rounding.
- **Version 2 — portfolio extension:** L-shape and dumbbell geometries, PCA and METIS, eight geometry/orientation cases, 16 geometry/partition-count cases, and five increasing mesh resolutions at k=8. Each case uses the same mesh for all methods.
- **Metrics:** cut dual-graph edges, unique shared mesh nodes, largest-partition imbalance relative to N/k, partition connectivity, and runtime. CSVs also report imbalance above the best attainable integer size.
- **Timing:** five repetitions per configuration (three above 30,000 triangles), single-thread BLAS, fixed seed, median time and min/max range. Mesh generation, plotting and general metrics are excluded from partitioning time. Input preparation is measured separately. METIS uses a requested 3% imbalance allowance; actual imbalance is reported and the comparison is not a strictly identical-balance contest.

## Run the notebook

### Google Colab

1. Upload [spectral_mesh_partitioning.ipynb](spectral_mesh_partitioning.ipynb) into Colab.
2. Select a CPU runtime; run all cells in order. The setup cell installs missing packages, and attempts to install Gmsh's system libraries if needed on Colab.
3. Set `FULL_BENCHMARK = False` in the setup cell for a quicker test (two smaller scalability targets and coarser multiway meshes). Default `True` reproduces the full experimental design.
4. Figures and CSVs are regenerated in `figures/` and `results/`.

The notebook contains the recorded run's outputs. Colab itself was not used for the recorded benchmark; runtimes and mesh counts can vary with the environment.

### Local Python

Python 3.12 is the tested version. From the repository root:

```bash
python -m venv .venv
# macOS/Linux
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt jupyterlab
jupyter lab spectral_mesh_partitioning.ipynb
```

On Debian/Ubuntu, Gmsh may need `sudo apt-get install libglu1-mesa libxft2 libxcursor1 libxinerama1`. On other systems, install the corresponding Gmsh runtime libraries if needed. The notebook is CPU-only. The package versions in `requirements.txt` match the tested environment.

A second full run on a different Linux machine (Python 3.13, same package versions) reproduced every non-timing value in `results/`; only runtimes differed.

## Repository layout

```text
.
├── spectral_mesh_partitioning.ipynb   # Both versions, code, explanations and recorded outputs
├── README.md
├── requirements.txt
├── .gitignore
├── figures/                          # Generated plots for both versions
└── results/                          # CSVs for each experiment + environment JSON
```

Useful starting points:
- [Version 1 baseline](results/v1_baseline.csv) and [theory checks](results/v1_theory.csv)
- [Geometry benchmark](results/v2_geometry.csv)
- [Multiway benchmark](results/v2_multiway.csv)
- [Scalability benchmark](results/v2_scaling.csv)
- [Matched comparison summary](results/v2_summary.csv)
- [Runtime–quality trade-off](figures/v2_quality_vs_cost.png)

## Limitations and future work

The study uses two-dimensional, conforming triangular meshes with equal element weights. Edge cut and interface-node counts approximate communication requirements; no solver, MPI execution, or speedup in FEM computation is measured. Coordinate bisection always splits along x, including during recursion; choosing the longest axis at each step would be a stronger geometric baseline, so PCA is the fairer geometric comparison. Exact integer balancing and METIS's relaxed tolerance can produce different quality–balance trade-offs. Spectral rounding and recursive splitting are heuristic. Results depend on geometry, mesh resolution, software versions and hardware. Larger-scale three-dimensional meshes and coupling to an actual MPI/PETSc solver are potential future studies, not part of the current implementation.

## References

- M. Fiedler, “Algebraic connectivity of graphs,” *Czechoslovak Mathematical Journal*, 23(2), 298–305, 1973.
- A. Pothen, H. D. Simon, and K.-P. Liou, “Partitioning sparse matrices with eigenvectors of graphs,” *SIAM Journal on Matrix Analysis and Applications*, 11(3), 430–452, 1990.
- G. Karypis and V. Kumar, “A Fast and High Quality Multilevel Scheme for Partitioning Irregular Graphs,” *SIAM Journal on Scientific Computing*, 20(1), 359–392, 1998.
- Duke University, MATH 465, Fall 2026 (course concepts).
- Gmsh, NumPy, SciPy and PyMETIS software documentation.
