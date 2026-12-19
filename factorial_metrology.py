import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

#Use this to locate the Excel file to be read; it MUST BE IN THE SAME FOLDER AS THIS CODE.

from pathlib import Path
archive = Path.cwd()

extensions = ['*.xlsx', '*.xls', '*.csv']
archives = []
for ext in extensions:
    archives.extend(a for a in archive.glob(ext) if not a.name.startswith('~$'))

if not archives:
    raise FileNotFoundError("No Excel or CSV files found in the current directory.")

else: #it must show the last modified file
    last_archive = max(archives, key=lambda a: a.stat().st_mtime)
    answer = input(f"Found the following files: {last_archive.name}, do you want to use this file?(y/n):")

    if answer.strip().lower() == 'y':
        file_path = last_archive
    else:
        archives.sort(key=lambda a: a.stat().st_mtime, reverse=True)
        print("Available files:")
        for i, a in enumerate(archives, start=1):
            print(f"{i}. {a.name}")
        selection = int(input("Enter the number of the file you want to use: "))
        file_path = archives[selection - 1]

if file_path.suffix == '.csv':
    data = pd.read_csv(file_path)

else:
    xls = pd.ExcelFile(file_path)
    sheets = xls.sheet_names

    if len(sheets) ==1:
        sheet_name = sheets[0]
    else:
        print("Available sheets:")
        for i, h in enumerate(sheets, start=1):
            print(f"{i}. {h}")
        sheet_name = sheets[int(input("Enter the number of the sheet you want to use: ")) - 1]
    data = xls.parse(sheet_name)

print (f"file uploaded: {file_path.name}")

#area of ​​standard descriptive statistics
#(By the way, in the original model, it was possible to include data based on concentration, but I removed it because this is an analysis of interactions, not a robustness analysis)

from IPython.display import display #(Ilove Jupyter Notebook <3 jeje)

print("\nDescriptive Statistics:")

general_summary = data[["Absorbance"]].agg(['count', 'mean', 'std', 'min', 'max', lambda x: x.var()])
general_summary = general_summary.rename(index={'<lambda>': 'var'})

display(general_summary.round(4))

#grouped descriptives

print("\nGrouped Descriptive Statistics:")
desc_ab = data.groupby(["A", "B"])[["Absorbance"]].agg(['count', 'mean', 'std', 'min', 'max', lambda x: x.var()]).reset_index()

desc_ab.columns = ['A', 'B',
                   'Absorbance_n', 'Absorbance_Mean', 'Absorbance_Std', 'Absorbance_Min', 'Absorbance_Max', 'Absorbance_Var']

desc_ab["variable(A)"] = desc_ab["A"].map({-1: "low level (-1)", 1: "high level (+1)"})
desc_ab["variable(B)"] = desc_ab["B"].map({-1: "low level (-1)", 1: "high level (+1)"})

datatable_var = desc_ab[["variable(A)", "variable(B)", "Absorbance_n", "Absorbance_Mean", "Absorbance_Std", "Absorbance_Min", "Absorbance_Max", "Absorbance_Var"]]

display(datatable_var.round(4))

#in here i will implement the factorial model of absorbances: μ + α(A) + β(B) + (αβ)(A×B) + ε

from IPython.display import display
print ("\nFactorial Model of Absorbances:")

model = smf.ols('Absorbance ~ C(A) * C(B)', data=data).fit()
display(model.summary()) 

residuals = model.resid
fitted_values = model.fittedvalues

from IPython.display import display
coef = pd.DataFrame({
    "coefficient": model.params,
    "std_error": model.bse,
    "t_value": model.tvalues,
    "p_value": model.pvalues
}).round(4)
display(coef)

#Validation of assumptions using the Shapiro-Wilk statistical test
#(I do not use Kolmogorov-Smirnov because this model is designed to analyze fewer than 50 data points)

print("\nValidation of Assumptions using the Shapiro-Wilk statistical test:")

stat, p_value = stats.shapiro(residuals)
print(f"w = {stat:.4f}, p-value = {p_value:.4f}")
normality = p_value > 0.05
#
display(residuals)

print("\nHomogeneity of variances (Levene):")
groups = [g["Absorbance"].to_numpy() for _, g in data.groupby(["A", "B"])]
stat_lev, p_lev = stats.levene(*groups, center='median')
print(f"W = {stat_lev:.4f}, p-value = {p_lev:.4f}")
if p_lev > 0.05:
    print("Variances are homogeneous (fail to reject H0).")
else:
    print("Variances are NOT homogeneous (reject H0).")
    
#Normality?
if p_value > 0.05:
    from IPython.display import display
    print("The residuals are normally distributed (fail to reject H0).")
    print("Two-factor ANOVA")

    table_anova = sm.stats.anova_lm(model, typ=2)
    table_anova ["Mean seq"] = table_anova["sum_sq"] / table_anova["df"]
    display(table_anova.round(6))

    SSE = table_anova.loc["Residual", "sum_sq"]
    SSR= table_anova.drop("Residual").loc[:, "sum_sq"].sum()
    SST = SSE + SSR
    print(f"\nSSE = {SSE:.6f}, SSR = {SSR:.6f}, SST = {SST:.6f}")

    names= ["A", "B", "A:B(interaction)"]
    p_terms = table_anova["PR(>F)"].drop("Residual")
    p_terms.index = names

#No-normality?
else:
    from IPython.display import display
    print("The residuals are not normally distributed (reject H0).")
    print("Permutation based-ANOVA")
    Y = data["Absorbance"].to_numpy(float)
    A = data["A"].to_numpy(float)
    B = data["B"].to_numpy(float)
    x = np.column_stack([np.ones(len(Y)), A, B, A * B])
    gl_e = len(Y) - x.shape[1]

    def stadistic_F(yv):
        beta = np.linalg.lstsq(x, yv, rcond=None)[0]
        sse = np.sum((yv - x @ beta) ** 2)
        ss = beta[1:] ** 2 * (x[:, 1:] ** 2).sum(axis=0)
        return ss / (sse / gl_e)

    F_obs = stadistic_F(Y)
    rng = np.random.default_rng(123)
    n_permutations = 10000
    p_permutations = []
    for j in range (3):
        xr = np.delete(x,1+j, axis=1)
        aj=xr @ np.linalg.lstsq(xr, Y, rcond=None)[0]
        res= Y-aj
        count = 0
        for _ in range(n_permutations):
            F_p = stadistic_F(aj + rng.permutation(res))[j]
            if F_p >= F_obs[j] - 1e-12:
                count += 1
        p_permutations.append((count + 1) / (n_permutations + 1))
        
    table_perm = pd.DataFrame({"F": F_obs, "P(perm)": p_permutations}, index=["A", "B", "A:B(interaction)"]).round(4)

    names= ["A", "B", "A:B(interaction)"]
    p_terms = pd.Series(p_permutations, index=names)
    display(table_perm)

#Histogram of residuals
#It will be a generic graphic :v
fig, ax = plt.subplots(1,2, figsize=(10, 4))
stats.probplot(residuals, dist="norm", plot=ax[0])
ax[0].set_title("Normal Q-Q Plot")
ax[1].hist(residuals, bins=10, edgecolor='black')
ax[1].set_title("Histogram of Residuals")
ax[1].set_xlabel("Residuals")
plt.tight_layout()
plt.show()

#include the interaction plots that will subsequently be used for the hypothesis analysis

from IPython.display import display
print("\nDifference in means between the levels (effects):")

AB= data["A"]*data["B"]
effects = pd.DataFrame({"Effect": {
    "A": data.loc[data["A"] == 1, "Absorbance"].mean() - data.loc[data["A"] == -1, "Absorbance"].mean(),
    "B": data.loc[data["B"] == 1, "Absorbance"].mean() - data.loc[data["B"] == -1, "Absorbance"].mean(),
    "A:B (Interaction)": data.loc[AB == 1, "Absorbance"].mean() - data.loc[AB == -1, "Absorbance"].mean(),
}}).round(4)
display(effects)

media_global = data["Absorbance"].mean()
fig, ax = plt.subplots(1,2,figsize=(10,4),sharey=True)
for axis, factor, name in zip(ax, ["A", "B"], ["Variable A", "Variable B"]):
    m = data.groupby(factor)["Absorbance"].mean()
    axis.plot(m.index, m.values, marker='o', linewidth=2)
    axis.axhline(media_global, color='gray', linestyle='--', label='Global Mean')
    axis.set_title(f'Principal Effects Plot for {name}')
    axis.set_xlabel(f"{name} Levels")
    axis.set_xticks([-1, 1])
ax[0].set_ylabel("Mean Absorbance")
ax[0].legend()
plt.tight_layout()
plt.show()

#Here, the interaction between variable A and variable B takes place

print("\nInteraction A:B")

means = data.groupby(["A", "B"])["Absorbance"].mean().unstack()
fig, ax = plt.subplots(figsize=(6, 4))
for level_b in means.columns:
    ax.plot(means.index, means[level_b], marker="o", linewidth=2,
            label=f"Variable B = {level_b:+d}")

ax.set_xticks([-1, 1])
ax.set_xlabel("Variable A Levels")
ax.set_ylabel("Mean Absorbance")
ax.set_title("Interaction Plot for A:B")
ax.legend()
plt.tight_layout()
plt.show()

#This is where you create box-and-whisker plots (boxplots)

print("\nBox-and-Whisker Plots (Boxplots):")

data["Processing_AB"] = data.apply(
    lambda r: f"A:{int(r['A']):+d} | B:{int(r['B']):+d}", axis=1)
fig, ax = plt.subplots(1,3, figsize=(15, 5), sharey=True)

#Here is the process of variable A
sns.boxplot(data=data, x="A", y="Absorbance", ax=ax[0], palette="Blues", width=0.45)
sns.stripplot(data=data, x="A", y="Absorbance", ax=ax[0], color="black", size=7, jitter=False)
ax[0].set_title("A Variable Boxplot")
ax[0].set_xlabel("Variable A Levels")
ax[0].set_ylabel("Absorbance")
ax[0].set_xticklabels(["Low Level (-1)", "High Level (+1)"])

#Here B
sns.boxplot(data=data, x="B", y="Absorbance", ax=ax[1], palette="Oranges", width=0.45)
sns.stripplot(data=data, x="B", y="Absorbance", ax=ax[1], color="black", size=7, jitter=False)
ax[1].set_title("B Variable Boxplot")
ax[1].set_xlabel("Variable B Levels")
ax[1].set_ylabel("Absorbance")
ax[1].set_xticklabels(["Low Level (-1)", "High Level (+1)"])

#Here A:B
order_ab = ["A:-1 | B:-1", "A:-1 | B:+1", "A:+1 | B:-1", "A:+1 | B:+1"]
sns.boxplot(data=data, x="Processing_AB", y="Absorbance", order=order_ab, ax=ax[2], palette="Set2", width=0.5)
sns.stripplot(data=data, x="Processing_AB", y="Absorbance", order=order_ab, ax=ax[2], color="black", size=7, jitter=False)
ax[2].set_title("Interaction A × B (Processing) Boxplot")
ax[2].set_xlabel("Variable A and B Levels combined")
ax[2].set_ylabel("")
ax[2].tick_params(axis='x', rotation=15)

plt.tight_layout()
plt.show()

#Here, the analysis of hypotenses is done to rule out H0 or Ha according to the results of the p-values 

from IPython.display import display
ALFA = 0.05

hypothesis= {
    
    "A": {
        "H0": "The mean absorbance is the same for both levels of variable A.",
        "Ha": "The mean absorbance is different for the two levels of variable A."
    },
    "B": {
        "H0": "The mean absorbance is the same for both levels of variable B.",
        "Ha": "The mean absorbance is different for the two levels of variable B."
    },
    "A:B(interaction)": {
        "H0": "There is no interaction effect between variables A and B on absorbance.",
        "Ha": "There is an interaction effect between variables A and B on absorbance."
    }
}

print ("\nHypothesis Analysis:")

file = []
for term, p in p_terms.items():
    decline = p < ALFA
    print(f"\n{term} | p= {p:.4f}")
    print(f" {hypothesis[term]}")
    print(f"  -> {'H0 is rejected (p < ' + str(ALFA) + ')' if decline else 'H0 is not rejected (p >= ' + str(ALFA) + ')'}")
    file.append({"Term": term, "p-value": round(p,4),
                 "Decision": "Reject H0" if decline else "Fail to Reject H0",})

display(pd.DataFrame(file).set_index("Term"))