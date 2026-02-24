import pandas as pd
import ast



## ===========================================================================================================
##                                  Functions
## ===========================================================================================================

        
# Function to sort mutation-like strings by middle number

def sort_mutations(mutation_list):

    def extract_number(m):
    
        digits = ''.join(filter(str.isdigit, m))
        return int(digits) if digits else float('inf')  # Non-numeric goes to end

    sorted_list = sorted(mutation_list, key=extract_number)
    
    return tuple(sorted_list)  # Convert to tuple
        
    
    
def process_pacbio_data(bar_for_df, bar_rev_df, mut_for_df, mut_rev_df):
    

    bar_for_df = bar_for_df[['Read', 'Mapping', 'Barcode', 'Insertions', 'Deletions', 'Mutations']]

    bar_rev_df = bar_rev_df[['Read', 'Mapping', 'Barcode', 'Insertions', 'Deletions', 'Mutations']]
    
    
    mut_for_df["Mutations"] = mut_for_df["Mutations"].str.split("[").str.get(1)
    mut_for_df["Mutations"] = mut_for_df["Mutations"].str.split("]").str.get(0)
    
    for_mutation_dict = {"C115T": "Null", "C160T": "L21F", "C214A": "Q39K", "A304G": "M69V", "A304C": "M69L", "G306C": "M69I",
                        "G409A": "E104K", "C589A": "R164S", "C589T": "R164C", "G590A": "R164H", "T644C": "M182T", "G811A": "G238S",
                         "G814A": "E240K", "C826A": "R244S", "C826T": "R244C", "G827A": "R244H", "C887T": "T265M", "G917T": "R275L",
                         "G917A": "R275Q", "A919G": "N276D"
                        }
    
    mut_forward_df = process_pacbio_mutation_part_data(mut_for_df, for_mutation_dict)
    
    mut_bar_df = pd.merge(mut_forward_df, bar_for_df, on = "Read")
    
    mut_bar_df.dropna(inplace=True)
    
    mut_bar_df = mut_bar_df[mut_bar_df['Barcode'].apply(lambda x: len(x) == 12)]
    
    
    
    mut_rev_df["Mutations"] = mut_rev_df["Mutations"].str.split("[").str.get(1)
    mut_rev_df["Mutations"] = mut_rev_df["Mutations"].str.split("]").str.get(0)
    
    rev_mutation_dict = {"G833A": "Null", "G788A": "L21F", "G734T": "Q39K", "T644C": "M69V", "T644G": "M69L", "C642G": "M69I",
                    "C539T": "E104K", "G359T": "R164S", "G359A": "R164C", "C358T": "R164H", "A304G": "M182T", "C137T": "G238S",
                     "C134T": "E240K", "G122T": "R244S", "G122A": "R244C", "C121T": "R244H", "G61A": "T265M", "C31A": "R275L",
                     "C31T": "R275Q", "T29C": "N276D"
                    }
    
    mut_reverse_df = process_pacbio_mutation_part_data(mut_rev_df, rev_mutation_dict)
    
    mut_bar_rev_df = pd.merge(mut_reverse_df, bar_rev_df, on = "Read")
    
    mut_bar_rev_df.dropna(inplace=True)
    
    mut_bar_rev_df = mut_bar_rev_df[mut_bar_rev_df['Barcode'].apply(lambda x: len(x) == 12)]
    
    
    
    nuc_in_df = pd.concat([mut_bar_df, mut_bar_rev_df], ignore_index=True)
    
    nuc_in_df['Sorted_mutated_AA'] = nuc_in_df['Mutations_AA'].apply(sort_mutations)
    
    nuc_in_df = nuc_in_df.rename(columns={"Insertions_x":"Ins_mut_aln",
                                        "Deletions_x":"Del_mut_aln",
                                         "Insertions_y":"Ins_bar_aln",
                                        "Deletions_y":"Del_bar_aln"
                                       })
    
    
    return nuc_in_df
    
    
def process_pacbio_mutation_part_data(df, mut_dict):
    
    aa_mut = []
    unwanted_mut = []
    for rows in df.itertuples():
        ind, read, ins, deletion, mut = rows
        x = mut.split(", ")
        cleaned_list = [item.replace("'", '') for item in x]

        aa_change = []
        unwanted_sub = []
        for item in cleaned_list:
            if item in mut_dict.keys():
                aa_change.append(mut_dict[item])
            elif item == "":
                aa_change.append("WT")
            else:
                unwanted_sub.append(item)
        aa_mut.append(aa_change)
        unwanted_mut.append(unwanted_sub)
    df['Mutations_AA'] = aa_mut
    df['Extra_Mutations'] = unwanted_mut




## ===============================================================================================================================================
##                                                              PacBio data analysis
## ===============================================================================================================================================



## ============== Replicate1 data ==============



nuc_bar_in1_for_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_output/nucleome_fowrard_barcode_In1.tsv",
                        sep="\t")
nuc_bar_in1_for_df["Mapping"] = "For"

nuc_bar_in1_rev_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_output/nucleome_reverse_barcode_In1.tsv",
                        sep="\t")
nuc_bar_in1_rev_df["Mapping"] = "Rev"

nuc_mut_in1_for_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_forward_In1.tsv",
                                sep="\t")
                                
nuc_mut_in1_rev_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_reverse_In1.tsv",
                                sep="\t")

nuc_in1_df = process_pacbio_data(nuc_bar_in1_for_df, nuc_bar_in1_rev_df, nuc_mut_in1_for_df, nuc_mut_in1_rev_df)

nuc_in1_df.to_csv("/home/anamika/TEM1_project/Nucleome_analyses/Nucleome_In1_mut_bar.tsv", sep="\t", index=False)




## ============== Replicate2 data ==============



nuc_bar_in2_for_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_output/nucleome_fowrard_barcode_In2.tsv",
                        sep="\t")
nuc_bar_in2_for_df["Mapping"] = "For"

nuc_bar_in2_rev_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_output/nucleome_reverse_barcode_In2.tsv",
                        sep="\t")
nuc_bar_in2_rev_df["Mapping"] = "Rev"

nuc_mut_in2_for_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_forward_In2.tsv",
                                sep="\t")
                                
nuc_mut_in2_rev_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_reverse_In2.tsv",
                                sep="\t")

nuc_in2_df = process_pacbio_data(nuc_bar_in2_for_df, nuc_bar_in2_rev_df, nuc_mut_in2_for_df, nuc_mut_in2_rev_df)

nuc_in2_df.to_csv("/home/anamika/TEM1_project/Nucleome_analyses/Nucleome_In2_mut_bar.tsv", sep="\t", index=False)



