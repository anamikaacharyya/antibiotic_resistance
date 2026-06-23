## ============ Import libraries ==============

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text


amp_single_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/Amp_single-mutants_fold_change_df.tsv", sep="\t", 
                            usecols = ["Sample", "T8_Fold_change_wrt_WT"])
amp_single_df.rename(columns={"T8_Fold_change_wrt_WT": "fitness"}, inplace=True)
amp_multi_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/Amp_multi-mutants_fold_change_df.tsv", sep="\t", 
                            usecols = ["Sample", "T8_Fold_change_wrt_WT"])
amp_multi_df.rename(columns={"T8_Fold_change_wrt_WT": "fitness"}, inplace=True)
cef_single_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/fold_change_figs_v2/Cef_single_mut_average_fitness.tsv", sep="\t", 
                            usecols = ["Sample","avg_fitness"])
cef_single_df.rename(columns={"avg_fitness": "fitness"}, inplace=True)
cef_multi_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/fold_change_figs_v2/Cef_multi_mut_average_fitness.tsv", sep="\t", 
                            usecols = ["Sample","avg_fitness"])
cef_multi_df.rename(columns={"avg_fitness": "fitness"}, inplace=True)



individual_dict = {
                        "R1": "('L21F', 'M182T', 'G238S')", 
                        "L71_1": "('L21F', 'E104K', 'M182T', 'G238S', 'T265M')",
                        "L72_1": "('Q39K', 'E104K', 'R164S', 'E240K')",
                        "L77_4": "('Q39K', 'E104K', 'G238S')",
                        "Clone52": "('M69V', 'E104K', 'R164S')",
                        "L76_3": "('Q39K', 'E104K', 'R164S', 'M182T', 'E240K')",
                        "Clone77": "('M182T', 'G238S', 'T265M', 'R275L', 'N276D')",
                        "T79_9": "('E104K', 'R164S', 'E240K', 'R275L', 'N276D')", 
                        "T80_17": "('Q39K', 'M69V', 'E104K', 'R164S', 'M182T', 'E240K', 'R275Q', 'N276D')",
                        "Q1": "('L21F', 'E104K', 'R164C', 'M182T', 'T265M', 'N276D')"
                      }



amp_df = pd.concat([amp_single_df, amp_multi_df])
cef_df = pd.concat([cef_single_df, cef_multi_df])

amp_cef_merged_df = pd.merge(amp_df, cef_df, on="Sample", how="inner")
amp_cef_merged_df["Sample"] = amp_cef_merged_df["Sample"].replace(individual_dict)


fig = plt.figure(figsize=(8,8))
ax = fig.add_subplot(1, 1, 1)

plt.xticks(fontsize=15)
plt.xlabel("Amp fitness", fontsize=15)
plt.yticks(fontsize=15)
plt.ylabel("Cef fitness", fontsize=15)

plt.axhline(y=0, color='r', linestyle='dashed')
plt.axvline(x=0, color='r', linestyle='dashed', linewidth=1, label="fitness of WT")

x = np.log2(amp_cef_merged_df.fitness_x)
y = np.log2(amp_cef_merged_df.fitness_y)
samples = amp_cef_merged_df['Sample']

# Scatter plot
points = ax.scatter(x, y, color='skyblue')

# Annotate only points where both x and y > 1
text_list = []
for i in range(len(x)):
    text_list.append(
        plt.text(
            x.iloc[i],
            y.iloc[i],
            samples.iloc[i],   # <-- annotate with sample name
            fontsize=9
        )
    )

# Adjust text to avoid overlaps
adjust_text(
    text_list,
    only_move={"points": "y", "texts": "y"},
    arrowprops=dict(arrowstyle="->", color="r", lw=0.5)
)
plt.legend()
plt.tight_layout()

plt.savefig("/home/anamika/TEM1_project/growth_curve_analysis/Fitness_tradeoff_logvalue.pdf", dpi=300)
