# HLL and HLLC for the 1D Euler equations

These are the three tests in Section 4.2. We use a first-order finite volume method with forward Euler and $\gamma=1.4$. For each test, HLL and HLLC use the same time steps and the same wave speed formulas.

## Running the tests

Keep `riemann.py` in the same folder as the notebooks. It contains the two fluxes, the conversion between primitive and conserved variables, and the wave speed estimates. The state in each cell is $(\rho,\rho u,E)$, where $E$ is the total energy per unit volume.

From this folder, run

```bash
python -m pip install numpy scipy matplotlib jupyterlab
jupyter lab
```

Open any notebook and select **Run All Cells**. Each test sets its own initial data and saves the figure in the same folder. Only the Lax test uses SciPy. We ran these tests with Python 3.12, NumPy 1.26.4, SciPy 1.16.2 and Matplotlib 3.9.2.

| Notebook | What we compare | Figure |
| --- | --- | --- |
| `01_stationary_contact.ipynb` | Mass flux at the jump and the density at t = 0.1 | `stationary_contact.png` |
| `02_lax_shock_tube.ipynb` | Density errors on 100, 200 and 400 cells at t = 1 | `lax_shock_tube.png` |
| `03_moving_contact.ipynb` | A fixed grid and a grid moving with the contact | `moving_contact.png` |

The [Lax initial states](https://github.com/PeikaiLi/lagrangian_ofdg_2d_simple_release/blob/main/src/cases/LaxCase.jl#L16-L52) come from the Julia project. We use even cell counts so that the initial jump lies on a cell face. The last test translates the whole grid at a constant speed. These 1D tests run independently of the 2D moving-mesh DG code.
