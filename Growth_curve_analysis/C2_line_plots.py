## ======= Import required libraries =======


import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import numpy as np
import os
import glob



## ========== Paths of directories ==========



input_dir = "/home/anamika/TEM1_project/growth_curve_analysis/data/"
output_dir = "/home/anamika/TEM1_project/growth_curve_analysis/"


## ========== Lists of single and multi-mutants ==========



single_mutants = ["WT", "L21F", "Q39K", "M69V", "M69I", "M69L","E104K", "R164S", 
                  "R164H", "M182T", "G238S", "E240K", "R244S", "R244C", "R244H", "T265M",
                 "R275L", "N276D"]
multi_mutants = ["WT", "L71_1", "L72_1", "L76_3", "L77_4", "T79_9", "T80_17", "Clone52", "Clone77", "Q1", "R1"]


## =========== Generation of growth curves from raw data ==========



file_paths = glob.glob(input_dir + "/*raw_data.txt")
amp_files = [fp for fp in file_paths if 'Amp_' in fp]
cef_files = [fp for fp in file_paths if 'Cef_' in fp]

## Function to generate growth curves as subplots for each mutant type for each antibiotic type ##

def get_growth_curve_subplots(ab_specific_files, antibiotic, mut_type_lst, mut_type):
    # Read all files
    dfs = [pd.read_csv(fp, sep="\t") for fp in ab_specific_files]
    
    # Convert Time column once per DataFrame
    for df in dfs:
        df["Time"] = pd.to_timedelta(df["Time"]).dt.total_seconds() / 3600
    
    # Create subplots
    fig, axes = plt.subplots(nrows=6, ncols=3, figsize=(10, 13), sharex=False)
    ax = axes.flatten()
    
    subplot_idx = 0
    wt_plotted = False   # flag to track if WT has already been plotted
    
    for mutant in mut_type_lst:

        for df in dfs:
            replicate_cols = [col for col in df.columns if col != 'Time']
            reps = [col for col in replicate_cols if col.startswith(mutant + '_')]
            
            # Skip WT if already plotted once
            if mutant == "WT" and wt_plotted:
                continue
            
            if reps:
                colors = cm.Blues(np.linspace(0.4, 1.2, len(reps)))
                for rep, color in zip(reps, colors):
                    ax[subplot_idx].plot(df['Time'], df[rep], marker='o', markersize=3, 
                                         label=rep, color=color)
    
                ax[subplot_idx].set_title(mutant, fontsize=10)
                ax[subplot_idx].set_xlabel("Time (h)", fontsize=9)
                ax[subplot_idx].set_ylabel("OD600", fontsize=9)
                ax[subplot_idx].set_ylim(0, 0.9)
                ax[subplot_idx].legend(fontsize='small', loc='best')
                subplot_idx += 1

                # Mark WT as plotted
                if mutant == "WT":
                    wt_plotted = True
    
    # Hide unused subplots
    for j in range(subplot_idx, len(ax)):
        ax[j].axis('off')
    
    fig.suptitle(f"Growth Curves of {antibiotic}-Selected {mut_type} Mutants", fontsize=16, y=0.95)
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(output_dir + antibiotic + "_" + mut_type + "_mutants_growth_curves.pdf", dpi=300)

## Call function to generate growth curves ##

get_growth_curve_subplots(cef_files, "Cef", multi_mutants, "Multi")
get_growth_curve_subplots(cef_files, "Cef", single_mutants, "Single")
get_growth_curve_subplots(amp_files, "Amp", multi_mutants, "Multi")
get_growth_curve_subplots(amp_files, "Amp", single_mutants, "Single")
