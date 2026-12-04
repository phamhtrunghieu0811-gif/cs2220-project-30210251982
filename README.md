# PRJ-03 | Numerical Methods study implementation
Educational reference implementation for a 24 m modified Warren truss. Review, adapt and explain each algorithm yourself; the brief requires individual implementation. Do not treat this as a validated bridge design.

## Assumptions to confirm
- 7 lower nodes at x=0,4,...,24 m and 3 upper nodes at x=4,12,20 m; 17 bars include 3 verticals. Both supported deck nodes receive the assigned 45 kN.
- Strut second moment of area is not assigned. Buckling CSV gives Pcr/I; dashboard I is illustrative and the compression ratios assume the same hypothetical 4 m pinned-fixed strut for comparison only.
- Synthetic deflection in `src/differentiation.py` is asymmetric and zero at both ends. It is independent of the truss solution, not measured sensor data.

## Run (Python 3.11 recommended)
```sh
pip install -r requirements.txt
python main.py
```
Or open `notebooks/main_analysis.ipynb` in Jupyter and run all cells. All CSVs and six 300 DPI PNGs plus standalone interactive `figures/dashboard.html` are regenerated. Open the HTML in a browser. No server is needed.

## File map
`src/model.py`: geometry/stiffness/reactions; `linear_solvers.py`: GE, LU, Jacobi, GS/SOR; `root_finders.py`: bisection, secant, Newton, fixed-point utility; `interpolation.py`: Lagrange, Newton, node placement; `differentiation.py`: finite differences, synthetic analytical reference, Taylor; `error_analyzer.py`: error measures; `main.py`: experiments and visualizations. `report/` contains a 19-page English report draft with actual generated results. `HUONG_DAN.md` provides Vietnamese instructions for running, adapting, presenting and submitting the work. Update the report with confirmed inputs, real GitHub link, references and submission details.

## Example findings
For the assumed geometry, vertical reactions are approximately 157.5 kN each, condition number approximately 418.77, and the first buckling root is 4.493409457909. Jacobi can hit the iteration cap at the strict relative tolerance 1e-12; SOR with grid-selected omega=1.8 converges more quickly. Degree-13 uniform interpolation exhibits strong end oscillations, while Chebyshev nodes reduce maximum error. See CSV files for actual results and local runtime. Bisection order column is theoretical (bracket width); other order estimates can be unavailable or unstable near round-off. Pole-free g avoids tan poles but does not guarantee Newton converges to the intended root for arbitrary initial guesses.
## Windows Execution Instructions

The following commands can be used to run the project on Windows with Python 3.11.9.

### Install Dependencies

```powershell
py -3.11 -m pip install -r requirements.txt
```

### Run the Numerical Analysis

```powershell
py -3.11 main.py
```

### Execute the Jupyter Notebook

```powershell
py -3.11 -m nbconvert --to notebook --execute notebooks/main_analysis.ipynb --inplace
```

### View the Results

- The `data/` directory contains numerical results in CSV format.
- The `figures/` directory contains six scientific figures and an interactive Bokeh dashboard.
- Open `figures/dashboard.html` in a web browser to explore the interactive visualization.
- The `report/` directory contains the project report.

These instructions support reproducibility of the numerical experiments on Windows.
