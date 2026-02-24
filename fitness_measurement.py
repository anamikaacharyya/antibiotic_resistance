## ============ Import libraries ==============

import pandas as pd
import numpy as np
import re
import ast
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.stats as stats
from adjustText import adjust_text
from scipy.stats import pearsonr, spearmanr


output_dir = "/home/anamika/TEM1_project/thesis_chapter3_figs_reproducible_data_v3/"


## ============= Number of Reads from Illumina Amplicon sequencing with UMI ============

in1_reads = 14005402
in2_reads = 11127666
amp1_reads = 13818076
amp2_reads = 12283998
cef1_reads = 12424518
cef2_reads = 13826941



## ==============================================================================================
##                                Function to calculate fitness 
## ==============================================================================================



def calculate_fitness_using_median(pacbio_df, illu_df, out_df, in_reads, out_reads, coding_indels_set):
    
    pacbio_illu_df = pd.merge(pacbio_df, illu_df, on="Barcode", how="inner")
    pacbio_illu_out_df = pd.merge(pacbio_illu_df, out_df,  on="Barcode", how="inner")
    pacbio_illu_out_df.rename(columns={"UMI_count_x":"UMI_In", "UMI_count_y":"UMI_Out"}, inplace=True)
    # pacbio_illu_out_df.rename(columns={"Total_UMI_x":"UMI_In", "Total_UMI_y":"UMI_Out"}, inplace=True) ## run this line if you want the calc based on total UMI count

    
    ## ===== WT fitness (WT without any indels) Read normalized ======

    
    WT_df = pacbio_illu_out_df[pacbio_illu_out_df.Sorted_mutated_AA.apply(lambda x: 'WT' in x)]
    WT_df = WT_df[(WT_df.Nuc_all_indels_mut_pos.apply(lambda x: len(x) == 0))]
    WT_df["WT_freq_change"] = (WT_df.UMI_Out/out_reads)/(WT_df.UMI_In/in_reads)
    WT_fitness = WT_df.WT_freq_change.median()

    
    ## ====== Null fitness ======

    
    Null_df = pacbio_illu_out_df[pacbio_illu_out_df.Sorted_mutated_AA.apply(lambda x: 'Null' in x)]
    Null_df["Null_freq_change"] = (Null_df.UMI_Out/out_reads)/(Null_df.UMI_In/in_reads)
    Null_fitness = Null_df.Null_freq_change.median()

    
    # Keep rows where none of the values in the list are in coding_indels_set
    wo_coding_indels_df = pacbio_illu_out_df[pacbio_illu_out_df['Nuc_all_indels_mut_pos'].apply
                            (lambda pos_list: all(p not in coding_indels_set for p in pos_list))]

    
    ## ====== Variants fitness =======

    
    wo_coding_indels_df["Freq_change"] = (wo_coding_indels_df.UMI_Out/out_reads)/(wo_coding_indels_df.UMI_In/in_reads)
    wo_coding_indels_df["Read_normalized_fitness_wrt_WT"] = wo_coding_indels_df.Freq_change/WT_fitness
    
    
    fitness_df = wo_coding_indels_df.groupby("Sorted_mutated_AA").agg({'Read_normalized_fitness_wrt_WT': ['median', 'std']})
    fitness_df.columns = ['_'.join(col).strip() if isinstance(col, tuple) else col for col in fitness_df.columns]
    fitness_df.reset_index(inplace=True)
    fitness_df["log2Fitness"] = np.log2(fitness_df.Read_normalized_fitness_wrt_WT_median)
    fitness_df["Mut_type"] = fitness_df.Sorted_mutated_AA.apply(len)
    return fitness_df



## =======================================================================================================
##                                         Reproducible data
## =======================================================================================================



def get_reproducible_data(rep1_fitness_df, rep2_fitness_df, ab_type):

    
    common_df = pd.merge(rep1_fitness_df, rep2_fitness_df, on="Sorted_mutated_AA", how = "inner")
    common_df.rename(columns={"Read_normalized_fitness_wrt_WT_median_x": "Rep1_fitness",
                                 "Read_normalized_fitness_wrt_WT_std_x": "Rep1_SD",
                                 "Read_normalized_fitness_wrt_WT_median_y": "Rep2_fitness",
                                 "Read_normalized_fitness_wrt_WT_std_y": "Rep2_SD",
                                  "log2Fitness_x": "log2_Rep1_fitness",
                                  "log2Fitness_y": "log2_Rep2_fitness"
                             }, inplace=True)

    quadrant_spec_df = common_df[((common_df.log2_Rep1_fitness>0) & 
    (common_df.log2_Rep2_fitness>0)) | ((common_df.log2_Rep1_fitness<0) & 
                                            (common_df.log2_Rep2_fitness<0))]
    # quadrant_spec_df.to_csv(output_dir + ab_type + "_quadrant_spec_data.tsv", sep="\t", index=False)
    return quadrant_spec_df



## =================================================================================================================
##             Function to get common variants between individual experiments data and library data
## =================================================================================================================



def get_common_variants_individual_and_library(df):

    values_to_remove = {'WT', 'Null'}  # use a set for fast lookup
    
    individual_dict = {
                        ('L21F', 'M182T', 'G238S'): "R1", 
                        ('L21F', 'E104K', 'M182T', 'G238S', 'T265M'): "L71_1",
                        ('Q39K', 'E104K', 'R164S', 'E240K'): "L72_1",
                        ('Q39K', 'E104K', 'G238S'): "L77_4",
                        ('M69V', 'E104K', 'R164S'): "Clone52",
                        ('Q39K', 'E104K', 'R164S', 'M182T', 'E240K'): "L76_3",
                        ('M182T', 'G238S', 'T265M', 'R275L', 'N276D'): "Clone77",
                        ('E104K', 'R164S', 'E240K', 'R275L', 'N276D'): "T79_9", 
                        ('Q39K', 'M69V', 'E104K', 'R164S', 'M182T', 'E240K', 'R275Q', 'N276D'): "T80_17",
                        ('L21F', 'E104K', 'R164C', 'M182T', 'T265M', 'N276D'): "Q1"
                      }

    df['Sorted_mutated_AA'] = df['Sorted_mutated_AA'].apply(lambda x: ast.literal_eval(x) if isinstance(x, str) else x)

    single_df = df[df.Sorted_mutated_AA.apply(lambda x: isinstance(x, (list, tuple)) and len(x) == 1)]   ## single mut data

    comp_df = single_df.copy(deep=True)
    
    for i, ele in df.iterrows():
        if ele[0] in individual_dict.keys():
            to_concat = df[df.Sorted_mutated_AA == ele[0]]
            to_concat.iloc[0,0] = individual_dict[ele[0]]
            comp_df = pd.concat([comp_df, to_concat])

    comp_df.Read_normalized_fitness_wrt_WT_median = comp_df.Read_normalized_fitness_wrt_WT_median.round(2)
    comp_df = comp_df[~comp_df['Sorted_mutated_AA'].apply(lambda x: isinstance(x, (list, tuple)) and bool(set(x) & values_to_remove))]
    comp_df.reset_index(inplace=True)
    comp_df.drop(columns=['index'], inplace=True)
    comp_df["Sorted_mutated_AA"] = comp_df.Sorted_mutated_AA.apply(lambda s: ','.join(s) if isinstance(s, tuple) else s)
    single_df["Sorted_mutated_AA"] = single_df.Sorted_mutated_AA.apply(lambda s: ','.join(s) if isinstance(s, tuple) else s)


    return single_df, comp_df


## ======================================================================================================================
##                          Function to plot distribution of fitness data of each replicates
## ======================================================================================================================



def plot_fitness_distribution(fitness_df, ab_type, replicate):

    
    fig = plt.figure(figsize=(6,5))
    plt.xticks(fontsize=15)
    plt.xlabel("log2Fitness", fontsize=15)
    plt.yticks(fontsize=15)
    plt.ylabel("Number", fontsize=15)
    ax = sns.histplot(data=fitness_df, x="log2Fitness", kde=True, color="tab:gray", edgecolor=None)
    median_val = np.median(fitness_df['log2Fitness'])  # distribution median
    plt.axvline(median_val, color='darkgreen', linestyle='--', label=f'Median = {median_val:.2f}')
    ax.lines[0].set_color('crimson')
    plt.axvline(x=0, color = 'blue', linestyle="--", label = "WT")
    plt.legend()
    fig.savefig(output_dir + ab_type + "_" + replicate + "_fitness_distribution" + ".pdf", dpi=300)


def boxplot_each_mutant_type(fitness_df, ab_type, replicate):
    
    # Drop rows where tuple is empty or exactly ('WT',) 
    fitness_df = fitness_df[~fitness_df["Sorted_mutated_AA"].isin([(), ('WT',)])]
    
    fig = plt.figure(figsize=(10,5))
    plt.xticks(fontsize=15)
    plt.xlabel("Mutant type", fontsize=15)
    plt.yticks(fontsize=15)
    plt.ylabel("log2Fitness", fontsize=15)
    ax = sns.boxplot(data = fitness_df, x = "Mut_type", y = "log2Fitness", color="tab:orange")
    plt.axhline(y=0, color = 'crimson', linestyle="--", label = "WT")
    plt.legend()
    fig.savefig(output_dir + ab_type + "_" + replicate + "_boxplot_distribution" + ".pdf", dpi=300)



## ==========================================================================================================
##                                Function to plot number of mutants
## ==========================================================================================================



def plot_output_mutant_number(fitness_df, ab_type, replicate):
    
    mut_num_fitness_dict = {}
    mut_beneficial_dict = {}
    mut_del_dict = {}

    
    total_mut = fitness_df.shape[0]
    for i, ele in fitness_df.iterrows():
        if ele[4] not in mut_num_fitness_dict.keys():
            mut_num_fitness_dict[ele[4]] = 1
        else:
            mut_num_fitness_dict[ele[4]] += 1

    beneficial_df = fitness_df[fitness_df.log2Fitness >= 1]
    beneficial_mut = beneficial_df.shape[0]
    
    for i, ele in beneficial_df.iterrows():
        if ele[4] not in mut_beneficial_dict.keys():
            mut_beneficial_dict[ele[4]] = 1
        else:
            mut_beneficial_dict[ele[4]] += 1


    
    del_df = fitness_df[fitness_df.log2Fitness <= -1]
    del_mut = del_df.shape[0]
    
    for i, ele in del_df.iterrows():        
        if ele[4] not in mut_del_dict.keys():
            mut_del_dict[ele[4]] = 1
        else:
            mut_del_dict[ele[4]] += 1

            
    df = pd.DataFrame(list(mut_num_fitness_dict.items()), columns=["Mut_type", "Number_total_mutants"])
    df2 = pd.DataFrame(list(mut_beneficial_dict.items()), columns=["Mut_type", "Number_beneficial_mutants"])
    df3 = pd.DataFrame(list(mut_del_dict.items()), columns=["Mut_type", "Number_deleterious_mutants"])
    
    dfm=pd.merge(df, df2, on="Mut_type", how="left")
    dfm = pd.merge(dfm, df3, on="Mut_type", how="left")
    dfm.fillna(0, inplace=True)
    
    # df_long = dfm.melt(id_vars="Mut_type", var_name="group", value_name="value")
    # df_long = df_long[~df_long["Mut_type"].isin([0])]

    
    # palette = { "Number_total_mutants": "tab:cyan",
    #             "Number_beneficial_mutants": "tab:purple" }

    df = df[~df["Mut_type"].isin([0])]

    df["Frequency"] = df.Number_total_mutants/total_mut
    
    fig = plt.figure(figsize=(5,5))
    
    # Define the full desired X range 
    desired_x = range(1, 13)     # 1 through 12
    
    # Reindex to include missing X values, fill missing Y with 0 
    df = df.set_index("Mut_type").reindex(desired_x, fill_value=0).reset_index() 

    plt.bar(df['Mut_type'], df["Frequency"], color="tab:cyan") 
    
    plt.xticks(desired_x, fontsize=15)
    plt.xlabel("Mutant type", fontsize=15)
    plt.yticks(fontsize=15)
    plt.ylabel("Frequency of mutants", fontsize=15)
    
    fig.savefig(output_dir + ab_type + "_" + replicate + "_mutant_number.pdf", dpi=300)

    dfm.loc[len(dfm)] = {"Mut_type": "Total", "Number_total_mutants": total_mut, "Number_beneficial_mutants": beneficial_mut, "Number_deleterious_mutants": del_mut}
    dfm.to_csv(output_dir + ab_type + "_" + replicate + "_Tot_vs_beneficial_vs_deleterious_count.tsv", sep="\t", index=False)



def plot_input_mutant_number(df, replicate):

    df["Mut_type"] = df.Sorted_mutated_AA.apply(len)
    
    mut_num_dict = {}
    
    for i, ele in df.iterrows():
        
        total_mut = df.shape[0]
        
        if ele[8] not in mut_num_dict.keys():
            mut_num_dict[ele[8]] = 1
        else:
            mut_num_dict[ele[8]] += 1


    df = pd.DataFrame(list(mut_num_dict.items()), columns=["Mut_type", "Number_total_mutants"])

    df = df[~df["Mut_type"].isin([0])]

    df["Frequency"] = df.Number_total_mutants/total_mut
    
    
    fig = plt.figure(figsize=(5,5))
    
    # Define the full desired X range 
    desired_x = range(1, 13)     # 1 through 12
    
    # Reindex to include missing X values, fill missing Y with 0 
    df = df.set_index("Mut_type").reindex(desired_x, fill_value=0).reset_index() 
    
    # Plot 
    plt.bar(df['Mut_type'], df["Frequency"], color="tab:purple") 
    
    plt.xticks(desired_x, fontsize=15)
    plt.xlabel("Mutant type", fontsize=15)
    plt.ylim(0, 0.25)
    plt.yticks(fontsize=15)
    plt.ylabel("Frequency of mutants", fontsize=15)
    fig.savefig(output_dir + "Input_" + replicate + "_mutant_number.pdf", dpi=300)


## =====================================================================================================
##                            Function to save percent mutation data
## =====================================================================================================



def save_percentage_mutation(fitness_df, ab_type, replicate):

    mut_residue_dict = {}
    mut_num_dict = {}
    mut_percent_dict = {}
    
    for i, ele in fitness_df[fitness_df.log2Fitness >= 1].iterrows():
        aa_res_lst = ele[0].split(",")
        if ele[4] not in mut_residue_dict.keys():
            mut_residue_dict[ele[4]] = {}
        if ele[4] not in mut_num_dict.keys():
            mut_num_dict[ele[4]] = 1
        else:
            mut_num_dict[ele[4]] += 1
        for aa in aa_res_lst:
            if aa not in mut_residue_dict[ele[4]].keys():
                mut_residue_dict[ele[4]][aa] = 1
            else:
                mut_residue_dict[ele[4]][aa] += 1
    
    for key, value in mut_residue_dict.items():
        for mut, num in value.items():
            perc = (num/mut_num_dict[key])*100
            mut_percent_dict.setdefault(key, {})[mut] = round(perc,2)
            mut_percent_dict[key].update({"num_beneficial_mutants": mut_num_dict[key]})

            
    df = pd.DataFrame.from_dict(mut_percent_dict, orient="index")
    df.fillna(0, inplace=True)
    df.to_csv(output_dir + ab_type + "_" + replicate + "_percent_mut_beneficial.tsv", sep="\t")


    
## ============================================================================================================
##                                  Function to plot correlation between replicates 
## ============================================================================================================



def plot_cor_and_reg_line(df, ab_type):


    # Compute correlations
    pearson_r, pearson_p = pearsonr(df['log2_Rep1_fitness'], 
                                    df['log2_Rep2_fitness'])
    spearman_rho, spearman_p = spearmanr(df['log2_Rep1_fitness'], 
                                         df['log2_Rep2_fitness'])
    
    plt.figure(figsize=(6, 5))
    sns.regplot(x='log2_Rep1_fitness', y='log2_Rep2_fitness', data=df,
                scatter_kws={'s': 60, 'color': 'teal'}, line_kws={'color': 'black'}, ci = None)
    
    # Annotate correlation coefficient
    plt.text(0.05, max(df['log2_Rep2_fitness']) * 0.95,
             f"Pearson r = {pearson_r:.3f} (p = {pearson_p:.3g})\n"
             f"Spearman ρ = {spearman_rho:.3f} (p = {spearman_p:.3g})",
             fontsize=10, bbox=dict(facecolor='white', edgecolor='gray'))
    
    
    plt.xlabel(f'Fitness log2 {ab_type} Replicate 1')
    plt.ylabel(f'Fitness log2 {ab_type} Replicate 2')
    plt.title(f'Correlation between {ab_type} replicates')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(output_dir + ab_type + "_cor_with_Unique_UMI.pdf", dpi=300)



## ============================================================================================================
##                     Function to plot correlation between individual experiments and replicates 
## ============================================================================================================



def plot_replicate_mean_cor(df, ab_type, mut_type):

    # Compute correlations
    pearson_r, pearson_p = pearsonr(df.iloc[:, 1], df['Mean_fitness'])
    spearman_rho, spearman_p = spearmanr(df.iloc[:, 1], df['Mean_fitness'])
    
    
    plt.figure(figsize=(5, 5))
    sns.regplot(x=df.iloc[:, 1], y='Mean_fitness', data=df,
                scatter_kws={'s': 60, 'color': 'teal'}, line_kws={'color': 'black'}, ci = None)
    
    # Annotate correlation coefficient
    plt.text(0.05, max(df['Mean_fitness']) * 0.95,
             f"Pearson r = {pearson_r:.3f} (p = {pearson_p:.3g})\n"
             f"Spearman ρ = {spearman_rho:.3f} (p = {spearman_p:.3g})",
             fontsize=10, bbox=dict(facecolor='white', edgecolor='gray'))
    
    
    plt.xlabel(f'{ab_type} fitness from individual experiments')
    plt.ylabel(f'{ab_type} fitness from PacBio')
    plt.title(f'Correlation between {ab_type} individual and PacBio {mut_type}')
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(output_dir + ab_type + "_individual_and_pacbio_mean_cor_"+ mut_type + ".pdf", dpi=300)



## ===================================================================================================================== 
##                                                      Replicate1 data
## =====================================================================================================================



## ========= PacBio (Nucleome informatics) and BarMap corrected data input =========


coding_indels_in1_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/input_for_corrected_comparison/Coding_illumina_corrected_mut_indels_freq_In1.tsv", sep="\t")
nuc_in1_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/Nucleome_In1_mut_bar.tsv", sep="\t",
                        usecols=["Read", "Barcode", "Mutations_AA", "Sorted_mutated_AA"])
nuc_indel_pos_in1_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/input_for_corrected_comparison/Nucleome_In1_all_indels_mut_merged.tsv", sep="\t", usecols=["Read", "Mapping", "Nuc_all_indels_mut_pos"])

nuc_indel_pos_in1_df.Nuc_all_indels_mut_pos = nuc_indel_pos_in1_df.Nuc_all_indels_mut_pos.apply(ast.literal_eval)

nuc_in1_df = pd.merge(nuc_in1_df, nuc_indel_pos_in1_df, on="Read", how="inner")

nuc_in1_df.Sorted_mutated_AA = nuc_in1_df.Sorted_mutated_AA.apply(ast.literal_eval)

in1_coding_indels_set = set(coding_indels_in1_df['Position'])



## ======= Illumina library In1 data =======



lib_in1_df = pd.read_csv("/home/TEM1_landscape_data/anamika/library_data/UMI_In_1_data/UMI_In_1_5prime_oneVariant_to_manyUMIs.txt",
                        sep="\t", usecols=['Barcodes', 'UMI_count', 'Total_UMI'])
lib_in1_df.rename(columns={'Barcodes':'Barcode'}, inplace=True)


in1_df = pd.merge(nuc_in1_df, lib_in1_df, on="Barcode", how="inner")

## ========= Amp1 data ==============



outAmp1_df = pd.read_csv("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_1_data/UMI_Out_Amp_1_5prime_oneVariant_to_manyUMIs.txt",
                        sep="\t", usecols=['Barcodes', 'UMI_count', 'Total_UMI'])
outAmp1_df.rename(columns={'Barcodes':'Barcode'}, inplace=True)

amp1_fitness_df = calculate_fitness_using_median(nuc_in1_df, lib_in1_df, outAmp1_df, in1_reads, amp1_reads, in1_coding_indels_set)



## ========= Cef1 data ================



outCef1_df = pd.read_csv("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Cef_1_data/UMI_Out_Cef_1_5prime_oneVariant_to_manyUMIs.txt",
                        sep="\t", usecols=['Barcodes', 'UMI_count', 'Total_UMI'])
outCef1_df.rename(columns={'Barcodes':'Barcode'}, inplace=True)

cef1_fitness_df = calculate_fitness_using_median(nuc_in1_df, lib_in1_df, outCef1_df, in1_reads, cef1_reads, in1_coding_indels_set)



## =======================================================================================================================
##                                                     Replicate2 data 
## =======================================================================================================================



## ========= PacBio and BarMap corrected data input =========

coding_indels_in2_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/input_for_corrected_comparison/Coding_illumina_corrected_mut_indels_freq_In2.tsv", sep="\t")
nuc_in2_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/Nucleome_In2_mut_bar.tsv", sep="\t",
                        usecols=["Read", "Barcode", "Mutations_AA", "Sorted_mutated_AA"])
nuc_indel_pos_in2_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/input_for_corrected_comparison/Nucleome_In2_all_indels_mut_merged.tsv", sep="\t", usecols=["Read", "Mapping", "Nuc_all_indels_mut_pos"])

nuc_indel_pos_in2_df.Nuc_all_indels_mut_pos = nuc_indel_pos_in2_df.Nuc_all_indels_mut_pos.apply(ast.literal_eval)

nuc_in2_df = pd.merge(nuc_in2_df, nuc_indel_pos_in2_df, on="Read", how="inner")

nuc_in2_df.Sorted_mutated_AA = nuc_in2_df.Sorted_mutated_AA.apply(ast.literal_eval)

in2_coding_indels_set = set(coding_indels_in2_df['Position'])



## ========= Illumina library In2 data ==========



lib_in2_df = pd.read_csv("/home/TEM1_landscape_data/anamika/library_data/UMI_In_2_data/UMI_In_2_5prime_oneVariant_to_manyUMIs.txt",
                        sep="\t", usecols=['Barcodes', 'UMI_count', 'Total_UMI'])
lib_in2_df.rename(columns={'Barcodes':'Barcode'}, inplace=True)


in2_df = pd.merge(nuc_in2_df, lib_in2_df, on="Barcode", how="inner")

## ======= Amp2 data ========



outAmp2_df = pd.read_csv("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_2_data/UMI_Out_Amp_2_5prime_oneVariant_to_manyUMIs.txt",
                        sep="\t", usecols=['Barcodes', 'UMI_count', 'Total_UMI'])
outAmp2_df.rename(columns={'Barcodes':'Barcode'}, inplace=True)

amp2_fitness_df = calculate_fitness_using_median(nuc_in2_df, lib_in2_df, outAmp2_df, in2_reads, amp2_reads, in2_coding_indels_set)


## ======== Cef2 data ==========



outCef2_df = pd.read_csv("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Cef_2_data/UMI_Out_Cef_2_5prime_oneVariant_to_manyUMIs.txt",
                        sep="\t", usecols=['Barcodes', 'UMI_count', 'Total_UMI'])
outCef2_df.rename(columns={'Barcodes':'Barcode'}, inplace=True)

cef2_fitness_df = calculate_fitness_using_median(nuc_in2_df, lib_in2_df, outCef2_df, in2_reads, cef2_reads, in2_coding_indels_set)



amp_reproducible_df = get_reproducible_data(amp1_fitness_df, amp2_fitness_df, "Amp")
cef_reproducible_df = get_reproducible_data(cef1_fitness_df, cef2_fitness_df, "Cef")

amp1_reproducible_fitness_df = amp1_fitness_df[amp1_fitness_df['Sorted_mutated_AA'].isin(amp_reproducible_df['Sorted_mutated_AA'])]
amp2_reproducible_fitness_df = amp2_fitness_df[amp2_fitness_df['Sorted_mutated_AA'].isin(amp_reproducible_df['Sorted_mutated_AA'])]
cef1_reproducible_fitness_df = cef1_fitness_df[cef1_fitness_df['Sorted_mutated_AA'].isin(cef_reproducible_df['Sorted_mutated_AA'])]
cef2_reproducible_fitness_df = cef2_fitness_df[cef2_fitness_df['Sorted_mutated_AA'].isin(cef_reproducible_df['Sorted_mutated_AA'])]



## =====================================================================================================================
##                                                   Individual experiment data
## =====================================================================================================================



## ======= Amp data ===============


amp_single_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/Amp_single-mutants_fold_change_df.tsv", sep="\t",
                           usecols = ["Sample", "T8_Fold_change_wrt_WT", "T8_SD"])

amp_multi_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/Amp_multi-mutants_fold_change_df.tsv", sep="\t",
                          usecols = ["Sample", "T8_Fold_change_wrt_WT", "T8_SD"])

amp_individual_df = pd.concat([amp_single_df, amp_multi_df])
amp_individual_df.reset_index(inplace=True)
amp_individual_df.drop(columns=["index"], inplace=True)


## ======== Cef data ==============


cef_single_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/fold_change_figs_v2/Cef_single_mut_average_fitness.tsv", 
                                sep="\t", usecols=["Sample", "avg_fitness"])
cef_multi_df = pd.read_csv("/home/anamika/TEM1_project/growth_curve_analysis/fold_change_figs_v2/Cef_multi_mut_average_fitness.tsv", 
                                sep="\t", usecols=["Sample", "avg_fitness"])

cef_individual_df = pd.concat([cef_single_df, cef_multi_df])
cef_individual_df.reset_index(inplace=True)
cef_individual_df.drop(columns=["index"], inplace=True)



## =========================================================================================================================
##                                         Common variants between individual and library data
## =========================================================================================================================



## ======== Amp1 fitness data =========

amp1_single_df, amp1_nuc_comp_df = get_common_variants_individual_and_library(amp1_fitness_df)

amp1_nuc_comp_df = pd.merge(amp_individual_df, amp1_nuc_comp_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")
amp1_single_df = pd.merge(amp_individual_df, amp1_single_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")


## ========= Amp2 fitness data ========


amp2_single_df, amp2_nuc_comp_df = get_common_variants_individual_and_library(amp2_fitness_df)

amp2_nuc_comp_df = pd.merge(amp_individual_df, amp2_nuc_comp_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")
amp2_single_df = pd.merge(amp_individual_df, amp2_single_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")


## ========= Cef1 fitness data =======


cef1_single_df, cef1_nuc_comp_df = get_common_variants_individual_and_library(cef1_fitness_df)

cef1_nuc_comp_df = pd.merge(cef_individual_df, cef1_nuc_comp_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")
cef1_single_df = pd.merge(cef_individual_df, cef1_single_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")


## ======= Cef2 fitness data ========


cef2_single_df, cef2_nuc_comp_df = get_common_variants_individual_and_library(cef2_fitness_df)

cef2_nuc_comp_df = pd.merge(cef_individual_df, cef2_nuc_comp_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")
cef2_single_df = pd.merge(cef_individual_df, cef2_single_df, left_on="Sample", right_on="Sorted_mutated_AA", how="inner")



## ====================================================================================================================== 
##                                                      Correlation plots
## ======================================================================================================================



## =========================== Between replicates ==============================



plot_cor_and_reg_line(amp_reproducible_df, "Amp")

plot_cor_and_reg_line(cef_reproducible_df, "Cef")



## ============================================================================================================================
##                                   Fitness distribution plot and mutant number plot of each replicates
## ============================================================================================================================


plot_input_mutant_number(in1_df, "Replicate1")


plot_input_mutant_number(in2_df, "Replicate2")

## ========== Amp1 data ==========


plot_fitness_distribution(amp1_reproducible_fitness_df, "Amp", "Replicate1")

boxplot_each_mutant_type(amp1_reproducible_fitness_df, "Amp", "Replicate1")

plot_output_mutant_number(amp1_reproducible_fitness_df, "Amp", "Replicate1")


## ========= Amp2 data ============


plot_fitness_distribution(amp2_reproducible_fitness_df, "Amp", "Replicate2")

boxplot_each_mutant_type(amp2_reproducible_fitness_df, "Amp", "Replicate2")

plot_output_mutant_number(amp2_reproducible_fitness_df, "Amp", "Replicate2")


## ======== Cef1 data =============


plot_fitness_distribution(cef1_reproducible_fitness_df, "Cef", "Replicate1")

boxplot_each_mutant_type(cef1_reproducible_fitness_df, "Cef", "Replicate1")

plot_output_mutant_number(cef1_reproducible_fitness_df, "Cef", "Replicate1")


## ======== Cef2 data ===========


plot_fitness_distribution(cef2_reproducible_fitness_df, "Cef", "Replicate2")

boxplot_each_mutant_type(cef2_reproducible_fitness_df, "Cef", "Replicate2")

plot_output_mutant_number(cef2_reproducible_fitness_df, "Cef", "Replicate2")



## =======================================================================================================================
##                                         Fitness tradeoff between two antibiotics
## =======================================================================================================================



amp_common_variants = pd.merge(amp1_reproducible_fitness_df, amp2_reproducible_fitness_df, on="Sorted_mutated_AA", how="inner")
amp_common_variants["log2Fitness_mean_across_replicates"] = (amp_common_variants.log2Fitness_x + amp_common_variants.log2Fitness_y)/2


cef_common_variants = pd.merge(cef1_reproducible_fitness_df, cef2_reproducible_fitness_df, on="Sorted_mutated_AA", how="inner")
cef_common_variants["log2Fitness_mean_across_replicates"] = (cef_common_variants.log2Fitness_x + cef_common_variants.log2Fitness_y)/2

amp_cef_merged_df = pd.merge(amp_common_variants, cef_common_variants, on="Sorted_mutated_AA", how="inner")
amp_cef_merged_df.rename(columns={"log2Fitness_mean_across_replicates_x":"log2Fitness_mean_across_replicates_Amp",
                                 "log2Fitness_mean_across_replicates_y":"log2Fitness_mean_across_replicates_Cef"
                                 }, inplace=True)

amp_cef_merged_df.to_csv(output_dir + "Fitness_tradeoff_input_data.tsv", sep="\t", index=False)


fig = plt.figure(figsize=(8,8))
ax = fig.add_subplot(1, 1, 1)

plt.xticks(fontsize=15)
plt.xlabel("Amp fitness", fontsize=15)
plt.yticks(fontsize=15)
plt.ylabel("Cef fitness", fontsize=15)

plt.axhline(y=0, color='r', linestyle='dashed')
plt.axvline(x=0, color='r', linestyle='dashed', label= "fitness of WT")

x = amp_cef_merged_df.log2Fitness_mean_across_replicates_Amp
y = amp_cef_merged_df.log2Fitness_mean_across_replicates_Cef
samples = amp_cef_merged_df['Sorted_mutated_AA']

# Scatter plot
points = ax.scatter(x, y, color='skyblue')

# Annotate only points where both x and y > 3
text_list = []
for i in range(len(x)):
    if x.iloc[i] > 3 and y.iloc[i] > 3:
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
plt.tight_layout()

plt.savefig(output_dir + "Fitness_tradeoff.pdf", dpi=300)



## =============================================================================================
##                          Mean replicate and individual correlation
## =============================================================================================


amp_mean_cor_df_all = pd.merge(amp1_nuc_comp_df, amp2_nuc_comp_df, on="Sorted_mutated_AA", how="inner")
amp_mean_cor_df_all["Mean_fitness"] = (amp_mean_cor_df_all.Read_normalized_fitness_wrt_WT_median_x +
                                       amp_mean_cor_df_all.Read_normalized_fitness_wrt_WT_median_y)/2
amp_mean_cor_df_all["SD_fitness"] = amp_mean_cor_df_all[['Read_normalized_fitness_wrt_WT_median_x', 'Read_normalized_fitness_wrt_WT_median_y']].std(axis=1)

plot_replicate_mean_cor(amp_mean_cor_df_all, "Amp", "all")


amp_mean_cor_df_single = pd.merge(amp1_single_df, amp2_single_df, on="Sorted_mutated_AA", how="inner")
amp_mean_cor_df_single["Mean_fitness"] = (amp_mean_cor_df_single.Read_normalized_fitness_wrt_WT_median_x +
                                          amp_mean_cor_df_single.Read_normalized_fitness_wrt_WT_median_y)/2
amp_mean_cor_df_single["SD_fitness"] = amp_mean_cor_df_single[['Read_normalized_fitness_wrt_WT_median_x', 'Read_normalized_fitness_wrt_WT_median_y']].std(axis=1)

plot_replicate_mean_cor(amp_mean_cor_df_single, "Amp", "single")


cef_mean_cor_df_all = pd.merge(cef1_nuc_comp_df, cef2_nuc_comp_df, on="Sorted_mutated_AA", how="inner")
cef_mean_cor_df_all["Mean_fitness"] = (cef_mean_cor_df_all.Read_normalized_fitness_wrt_WT_median_x +
                                       cef_mean_cor_df_all.Read_normalized_fitness_wrt_WT_median_y)/2
cef_mean_cor_df_all["SD_fitness"] = cef_mean_cor_df_all[['Read_normalized_fitness_wrt_WT_median_x', 'Read_normalized_fitness_wrt_WT_median_y']].std(axis=1)

plot_replicate_mean_cor(cef_mean_cor_df_all, "Cef", "all")


cef_mean_cor_df_single = pd.merge(cef1_single_df, cef2_single_df, on="Sorted_mutated_AA", how="inner")
cef_mean_cor_df_single["Mean_fitness"] = (cef_mean_cor_df_single.Read_normalized_fitness_wrt_WT_median_x +
                                          cef_mean_cor_df_single.Read_normalized_fitness_wrt_WT_median_y)/2
cef_mean_cor_df_single["SD_fitness"] = cef_mean_cor_df_single[['Read_normalized_fitness_wrt_WT_median_x', 'Read_normalized_fitness_wrt_WT_median_y']].std(axis=1)

plot_replicate_mean_cor(cef_mean_cor_df_single, "Cef", "single")


## ============================================ Fitness data store ==============================


amp1_reproducible_fitness_df = amp1_reproducible_fitness_df[~amp1_reproducible_fitness_df["Sorted_mutated_AA"].isin([(), ('WT',)])]
amp1_reproducible_fitness_df["Sorted_mutated_AA"] = amp1_reproducible_fitness_df.Sorted_mutated_AA.apply(lambda s: ','.join(s))
amp1_reproducible_fitness_df.to_csv(output_dir + "Amp1_fitness_data.tsv", index = False, sep = "\t", float_format="%.2f")
save_percentage_mutation(amp1_reproducible_fitness_df, "Amp", "Replicate1")


amp2_reproducible_fitness_df = amp2_reproducible_fitness_df[~amp2_reproducible_fitness_df["Sorted_mutated_AA"].isin([(), ('WT',)])]
amp2_reproducible_fitness_df["Sorted_mutated_AA"] = amp2_reproducible_fitness_df.Sorted_mutated_AA.apply(lambda s: ','.join(s))
amp2_reproducible_fitness_df.to_csv(output_dir + "Amp2_fitness_data.tsv", index = False, sep = "\t", float_format="%.2f")
save_percentage_mutation(amp2_reproducible_fitness_df, "Amp", "Replicate2")


cef1_reproducible_fitness_df = cef1_reproducible_fitness_df[~cef1_reproducible_fitness_df["Sorted_mutated_AA"].isin([(), ('WT',)])]
cef1_reproducible_fitness_df["Sorted_mutated_AA"] = cef1_reproducible_fitness_df.Sorted_mutated_AA.apply(lambda s: ','.join(s))
cef1_reproducible_fitness_df.to_csv(output_dir + "Cef1_fitness_data.tsv", index = False, sep = "\t", float_format="%.2f")
save_percentage_mutation(cef1_reproducible_fitness_df, "Cef", "Replicate1")


cef2_reproducible_fitness_df = cef2_reproducible_fitness_df[~cef2_reproducible_fitness_df["Sorted_mutated_AA"].isin([(), ('WT',)])]
cef2_reproducible_fitness_df["Sorted_mutated_AA"] = cef2_reproducible_fitness_df.Sorted_mutated_AA.apply(lambda s: ','.join(s))
cef2_reproducible_fitness_df.to_csv(output_dir + "Cef2_fitness_data.tsv", index = False, sep = "\t", float_format="%.2f")
save_percentage_mutation(cef2_reproducible_fitness_df, "Cef", "Replicate2")



