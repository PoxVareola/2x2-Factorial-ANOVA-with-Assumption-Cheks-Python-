# Factorial Metrology: 2x2 Factorial ANOVA with Assumption Checks

A Python script that analyzes a **2x2 factorial design** (two factors, two levels each) on absorbance data, with a focus on the **interaction** between factors. It checks the statistical assumptions first and then picks the right test for you.

## About this project

I'm a microbiology and bioanalysis student, not a programmer, and I'm learning Python as I go. This script started as part of a method validation assignment and I later adapted it so it can be reused with other datasets. It's a work in progress, so feedback is very welcome.

## What it does

1. Reads an Excel (`.xlsx`, `.xls`) or `.csv` file from the same folder as the script.
2. Prints descriptive statistics, overall and by factor combination.
3. Fits the factorial model: `Absorbance ~ A * B`.
4. Checks the assumptions on the residuals:
   - **Normality:** Shapiro-Wilk test (I use it instead of Kolmogorov-Smirnov because the datasets are small, under 50 observations).
   - **Homogeneity of variances:** Levene test.
5. Chooses the test based on normality:
   - Residuals are normal: **two-way ANOVA** (Type II).
   - Residuals are not normal: **permutation-based ANOVA** (10,000 permutations).
6. Draws plots: Q-Q plot, histogram of residuals, main effects plots, interaction plot and boxplots.
7. Prints a hypothesis summary (H0 / Ha) for A, B and A:B at alpha = 0.05.

## Input format

Your file needs these three columns (names are case-sensitive):

| Column | Description |
|--------|-------------|
| `A` | Factor A, coded as `-1` (low level) or `+1` (high level) |
| `B` | Factor B, coded as `-1` (low level) or `+1` (high level) |
| `Absorbance` | Measured response |

Example:

| A | B | Absorbance |
|----|----|-----------|
| -1 | -1 | 0.412 |
| -1 | -1 | 0.409 |
| -1 | +1 | 0.455 |
| +1 | -1 | 0.390 |
| +1 | +1 | 0.521 |

These numbers are made up, just to show the layout. You need **replicates** for each combination of A and B, otherwise the model has no degrees of freedom for the error.

> **Note:** please don't upload real or confidential lab data to a public repository.

## How to run

The script is meant to be run in **Jupyter Notebook / JupyterLab** (or VS Code with the Jupyter extension), because it uses `display()` and inline plots.

```bash
pip install -r requirements.txt
```

1. Put your data file in the same folder as `factorial_metrology.py`.
2. Run the script. It will ask you to confirm the most recently modified file (or choose another one) and, for Excel files with several sheets, which sheet to use.

## Requirements

- Python 3.9 or newer
- pandas, numpy, matplotlib, seaborn, statsmodels, scipy, openpyxl, ipython

## Limitations

- Only for **2x2 designs** with factors coded as -1 / +1.
- Column names are fixed (`A`, `B`, `Absorbance`).
- Levene's test is reported, but it doesn't change which test is run.
- It's a single script and not a package, and it has no automated tests yet.

## Next steps

- Make column names and factor labels configurable.
- Add a residuals vs. fitted values plot.
- Add a robust ANOVA option for when variances are not homogeneous.
- Support designs with more factors or levels.

## A note on AI

I wrote the script and then reviewed and debugged it with the help of an AI assistant (Claude). I'm still learning, so I try to understand every part before keeping it.


## Author

POXVareola· [GitHub]
