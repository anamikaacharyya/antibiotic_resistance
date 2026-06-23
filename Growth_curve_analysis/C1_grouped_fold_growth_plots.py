## ======== Import required libraries =======


import pandas as pd
import matplotlib.pyplot as plt
import statistics
import ast
import re
import seaborn as sns
import scipy.stats as stats
import numpy as np
import os


## ========= Paths to folders =======


data_dir = "/home/anamika/TEM1_project/growth_curve_analysis/data/"
fold_change_dir = "/home/anamika/TEM1_project/growth_curve_analysis/fold_change_v3/"
output_dir = "/home/anamika/TEM1_project/growth_curve_analysis/"


## ========= Lists of single and multi-mutants =========



single_mutants = ["L21F", "Q39K", "M69V", "M69I", "M69L","E104K", "R164S", 
                  "R164H", "M182T", "G238S", "E240K", "R244S", "R244C", "R244H", "T265M",
                 "R275L", "N276D"]
multi_mutants = ["L71_1", "L72_1", "L76_3", "L77_4", "T79_9", "T80_17", "Clone52", "Clone77", "Q1", "R1"]



## ======== Function to calculate mean and SD of each mutants =========



'''
This function is used to get the mean and OD wrt WT. First, mean of fold change of WT replicates are calculated.
Then, fold change of samples including WT are divided by mean of WT to get fold change w.r.t. WT for each sample and replicates.
Then all of these fold change w.r.t. WT are averaged across replicates and SD was calculated.
The mean and SD values are stored based on time points.

'''

def get_mean_and_SD(df, ab, date, time_point):

    col_name = df.columns[1]

    ref_mean = df[df['Sample'].str.startswith('WT_')][col_name].mean()
    df['Normalized'] = df[col_name] / ref_mean
    
    df['Group'] = df['Sample'].str.rsplit('_', n=1).str[0]  # Extract sample names from right, only once 
    
    summary_df = df.groupby('Group')['Normalized'].agg(['mean', 'std']).reset_index()
    summary_df = summary_df.round(2)
    summary_df.rename(columns = {"Group": "Sample", "std": f"{time_point}_SD", "mean": f"{time_point}_Fold_change_wrt_WT"}, inplace = True)

    time_specific_dir = time_point
    output_path = os.path.join(fold_change_dir, time_specific_dir)
    os.makedirs(output_path, exist_ok=True)
    summary_df.to_csv(output_path + "/" + ab + "_" + date + "_" + time_point + "_" + "Mean_SD.tsv", sep = "\t", index = False)



## ============= Function to get differernt time points data from directories ================



def get_time_points_data(data_folder, time_point, ab_type):
    
    
    dir_list = os.listdir(data_folder+time_point)
    
    df_mod = pd.DataFrame()
    for files in dir_list:
        if files.startswith(ab_type) and files.endswith(".tsv"):
            df = pd.read_csv(data_folder + time_point + "/" + files, sep="\t")
            df_mod = pd.concat([df_mod, df])
    df_mod.reset_index(inplace=True)
    df_mod.drop(columns=["index"], inplace=True)
    single_mut_df = df_mod[df_mod['Sample'].isin(single_mutants)]
    single_mut_df['Sample'] = pd.Categorical(single_mut_df['Sample'], categories=single_mutants, ordered=True)
    single_mut_df = single_mut_df.sort_values('Sample').reset_index(drop=True)
    multi_mut_df = df_mod[df_mod['Sample'].isin(multi_mutants)]
    multi_mut_df['Sample'] = pd.Categorical(multi_mut_df['Sample'], categories=multi_mutants, ordered=True)
    multi_mut_df = multi_mut_df.sort_values('Sample').reset_index(drop=True)
    return single_mut_df, multi_mut_df



## ============== Function to plot grouped bar plots for each type of data =============



def plot_grouped_bar_graph(df, ab_type, mut_type):

    
    # Bar positions
    n_groups = len(df)                 # number of sample groups
    n_timepoints = 4                   # number of time points
    bar_height = 0.8    # total vertical space per group divided among bars
    spacing = bar_height * n_timepoints + 0.8  # Space between groups

    y_base = np.arange(n_groups) * spacing   # base y-position for each group

    y_offsets = np.linspace(-bar_height * (n_timepoints - 1) / 2,
                      bar_height * (n_timepoints - 1) / 2,
                      n_timepoints)

    y_pos_t4 = y_base + y_offsets[0]
    y_pos_t8 = y_base + y_offsets[1]
    y_pos_t12 = y_base + y_offsets[2]
    y_pos_t16 = y_base + y_offsets[3]

    plt.figure(figsize=(8,8))
    # Plot t4/t0
    plt.barh(
        y_pos_t4,
        width=df['T4_Fold_change_wrt_WT'],
        xerr=df['T4_SD'],
        height=bar_height,
        # color="#4E937A",
        color='tab:blue',
        label='t4/t0',
        capsize=4,
        error_kw={'elinewidth': 0.5,
                 'capsize': 0.5,
                 'capthick':0.5}  
    )
    
    # Plot t8/t0
    plt.barh(
        y_pos_t8,
        width=df['T8_Fold_change_wrt_WT'],
        xerr=df['T8_SD'],
        height=bar_height,
        # color="#B4656F",
        color='tab:olive',
        label='t8/t0',
        capsize=4,
        error_kw={'elinewidth': 0.5,
                 'capsize': 0.5,
                 'capthick':0.5}  
    )
    # Plot t12/t0
    plt.barh(
        y_pos_t12,
        width=df['T12_Fold_change_wrt_WT'],
        xerr=df['T12_SD'],
        height=bar_height,
        # color="#948392",
        color='tab:purple',
        label='t12/t0',
        capsize=4,
        error_kw={'elinewidth': 0.5,
                 'capsize': 0.5,
                 'capthick':0.5}  
    )
    # Plot t16/t0
    plt.barh(
        y_pos_t16,
        width=df['T16_Fold_change_wrt_WT'],
        xerr=df['T16_SD'],
        height=bar_height,
        # color="#4281A4",
        color='tab:green',
        label='t16/t0',
        capsize=4,
        error_kw={'elinewidth': 0.5,
                 'capsize': 0.5,
                 'capthick':0.5}   
    )
    
    # Formatting
    plt.yticks(y_base, df['Sample'])
    plt.axvline(x=1, color='red', linestyle='--', linewidth=1, label="Fold change of WT")
    plt.xlabel('Fold change wrt WT')
    plt.title(f"{ab_type} {mut_type} grouped bar plot")
    # plt.grid(True)
    plt.legend()
    plt.gca().invert_yaxis()  # This flips the order
    plt.tight_layout()
    plt.savefig(output_dir + ab_type + "_" + mut_type + "_grouped_bar_plot.pdf", dpi = 300)
    plt.show()
    # plt.close()

    df.to_csv(output_dir + ab_type + "_" + mut_type + "_fold_change_df.tsv", sep="\t", index=False)




## ========== Main program ================




dir_list = os.listdir(data_dir)
for files in dir_list:
    if files.endswith("raw_data.txt"):
        print(files)
        info = files.split("_")
        exp_date = info[1]
        print(exp_date)
        antibiotic = info[0]
        print(antibiotic)
        input_df = pd.read_csv(data_dir + files, sep="\t")
        # Convert time format to hours
        input_df["Time"] = pd.to_timedelta(input_df["Time"]).dt.total_seconds() / 3600

        # Declare a new df to store the different time point fold change
        df = pd.DataFrame(columns=["Sample", "t4/t0", "t6/t0", "t8/t0", "t10/t0", "t12/t0", "t16/t0"])
        df["Sample"] = input_df.columns[1:]
        
        # Step 1: Get the 0-hour row
        zero_hour_row = input_df[input_df['Time'] == 0].iloc[0]
        
        # Step 2: Get the first row after 1 hour (Time >= 1.0)
        four_hour_row = input_df[input_df['Time'] >= 4.0].iloc[0]
        six_hour_row = input_df[input_df['Time'] >= 6.0].iloc[0]
        eight_hour_row = input_df[input_df['Time'] >= 8.0].iloc[0]
        ten_hour_row = input_df[input_df['Time'] >= 10.0].iloc[0]
        twelve_hour_row = input_df[input_df['Time'] >= 12.0].iloc[0]
        sixteen_hour_row = input_df[input_df['Time'] >= 16.0].iloc[0]
        
        # Step 3: Divide each column (excluding 'Time') and store results for fold change
        columns_to_divide = input_df.columns[1:]  # exclude 'Time'
        time4ratio = [four_hour_row[col] / zero_hour_row[col] for col in columns_to_divide]
        time6ratio = [six_hour_row[col] / zero_hour_row[col] for col in columns_to_divide]
        time8ratio = [eight_hour_row[col] / zero_hour_row[col] for col in columns_to_divide]
        time10ratio = [ten_hour_row[col] / zero_hour_row[col] for col in columns_to_divide]
        time12ratio = [twelve_hour_row[col] / zero_hour_row[col] for col in columns_to_divide]
        time16ratio = [sixteen_hour_row[col] / zero_hour_row[col] for col in columns_to_divide]

        df["t4/t0"] = time4ratio
        df["t6/t0"] = time6ratio
        df["t8/t0"] = time8ratio
        df["t10/t0"] = time10ratio
        df["t12/t0"] = time12ratio
        df["t16/t0"] = time16ratio
        
        get_mean_and_SD(df[['Sample', 't4/t0']], antibiotic, exp_date, "T4")
        get_mean_and_SD(df[['Sample', 't6/t0']], antibiotic, exp_date, "T6")
        get_mean_and_SD(df[['Sample', 't8/t0']], antibiotic, exp_date, "T8")
        get_mean_and_SD(df[['Sample', 't10/t0']], antibiotic, exp_date, "T10")
        get_mean_and_SD(df[['Sample', 't12/t0']], antibiotic, exp_date, "T12")
        get_mean_and_SD(df[['Sample', 't16/t0']], antibiotic, exp_date, "T16")




times = ["T4", "T8", "T12", "T16"]

single_mut_amp_agg_df = pd.DataFrame()
multi_mut_amp_agg_df = pd.DataFrame()
single_mut_cef_agg_df = pd.DataFrame()
multi_mut_cef_agg_df = pd.DataFrame()

for i in range(len(times)):
    single_amp, multi_amp = get_time_points_data(fold_change_dir, times[i], "Amp")
    single_cef, multi_cef = get_time_points_data(fold_change_dir, times[i], "Cef")
    if i == 0: ##(T4 time point data concatenated as the left df was empty to start with)
        single_mut_amp_agg_df = pd.concat([single_mut_amp_agg_df, single_amp])
        multi_mut_amp_agg_df = pd.concat([multi_mut_amp_agg_df, multi_amp])
        single_mut_cef_agg_df = pd.concat([single_mut_cef_agg_df, single_cef])
        multi_mut_cef_agg_df = pd.concat([multi_mut_cef_agg_df, multi_cef])
    else:
        single_mut_amp_agg_df = pd.merge(single_mut_amp_agg_df, single_amp, on="Sample", how = "inner")
        multi_mut_amp_agg_df = pd.merge(multi_mut_amp_agg_df, multi_amp,  on="Sample", how = "inner")       
        single_mut_cef_agg_df = pd.merge(single_mut_cef_agg_df, single_cef, on="Sample", how = "inner")
        multi_mut_cef_agg_df = pd.merge(multi_mut_cef_agg_df, multi_cef,  on="Sample", how = "inner")

plot_grouped_bar_graph(single_mut_amp_agg_df, "Amp", "single-mutants")
plot_grouped_bar_graph(multi_mut_amp_agg_df, "Amp", "multi-mutants")
plot_grouped_bar_graph(single_mut_cef_agg_df, "Cef", "single-mutants")
plot_grouped_bar_graph(multi_mut_cef_agg_df, "Cef", "multi-mutants")



