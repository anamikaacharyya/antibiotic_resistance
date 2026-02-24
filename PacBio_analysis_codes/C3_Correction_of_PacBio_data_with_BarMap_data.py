import pandas as pd
import numpy as np
import re
import ast
from collections import defaultdict
import scipy.stats as stats
import statistics



## ===================================================================================================================================================
##                                         Functions to separate out BarMap indels data
## ===================================================================================================================================================



'''
    get_ins_del_mut_123() function is written to extract indels from BarMap 1, 2, and 3 combinations. 
    Mapping of variants contaibibg same barcode from different reads with are separated by "||".
    Variant itself is separated by "_#_", where the 1st part comes from BarMap end ins, 2nd from BarMap end del, 3rd is the mut or substitution
    4th is added from promoter region mapped ins, 5th is promoter region del. 6th is promoter region mutation. Promoter region starts right after 12N barcodes.

    get_ins_del_mut_4() function is for BarMap4 combination.
    Here, no promoter region is mapped due to bad quality of data from sequencing. So, variants have 3 parts separated by "_#_".
    Rest explanation is same as the earlier function.
'''


ntd_to_aa_change_dict = {'G26T':'Q39K', 'G80A':'L21F', 'G125A':'Null', 'C33T':'E104K', 'C136G':'M69I',
                        'T138C':'M69V', 'T138G':'M69L', 'A26G':'M182T', 'C80T':'R164H', 'G81T':'R164S',
                        'G81A':'R164C', 'T29C':'N276D', 'C31A':'R275L', 'C31T':'R275Q', 'G61A':'T265M',
                        'C121T':'R244H', 'G122A':'R244C', 'G122T':'R244S', 'C134T':'E240K', 'C137T':'G238S'}
                        
  
def get_ins_del_mut_123(lst):
    all_comb = [[], [], [], [], [], []]  #### 0. Insertion, 1. Deletion, 2. Mutation, 3. Prom_and_part_coding_insertion, 4. Prom_and_part_coding_deletion, 5. Prom_and_part_coding_mutation

    var = lst.split("||")
    for item in var:
        if not item.startswith("+"):
            comb = item.split("_#_")
            # print(comb)
            if comb[0] != '':
                temp_comb0 = comb[0]
                if ',' in temp_comb0:
                    x = temp_comb0.split(',')
                    for ele in x:
                        all_comb[0].append(ele.split(" ")[0])
                else:
                    all_comb[0].append(comb[0].split(" ")[0])
            if comb[1] != '':
                temp_comb1 = comb[1]
                if ',' in temp_comb1:
                    x = temp_comb1.split(',')
                    for ele in x:
                        all_comb[1].append(ele)
                else:
                    all_comb[1].append(comb[1])
            if comb[2] != '':
                temp_comb2 = comb[2]
                if ',' in temp_comb2:
                    x = temp_comb2.split(',')
                    for ele in x:
                        if ele.split(" ")[0] not in ntd_to_aa_change_dict.keys():
                            all_comb[2].append(ele.split(" ")[0])
                else:
                    if temp_comb2.split(" ")[0] not in ntd_to_aa_change_dict.keys():
                        all_comb[2].append(temp_comb2.split(" ")[0])
            if comb[3] != '':
                temp_comb3 = comb[3]
                if ',' in temp_comb3:
                    x = temp_comb3.split(',')
                    for ele in x:
                        all_comb[3].append(ele.split(" ")[0])
                else:
                    all_comb[3].append(comb[3].split(" ")[0])
            if comb[4] != '':
                temp_comb4 = comb[4]
                if ',' in temp_comb4:
                    x = temp_comb4.split(',')
                    for ele in x:
                        all_comb[4].append(ele)
                else:
                    all_comb[4].append(comb[4])
    
            if comb[5] != '' and not comb[5].startswith(":"):
                temp_comb5 = comb[5]
                if ',' in temp_comb5:
                    x = temp_comb5.split(',')
                    for ele in x:
                        all_comb[5].append(ele.split(" ")[0])
                else:
                    all_comb[5].append(comb[5].split(" ")[0])

    return all_comb


def get_ins_del_mut_4(lst):
    all_comb = [[], [], []]    #### 0. Insertion, 1. Deletion, 2. Mutations
    var = lst.split("||")
    # print(var)
    for item in var:
        if not item.startswith("+"):
            comb = item.split("_#_")
            if comb[0] != '':
                temp_comb0 = comb[0]
                if ',' in temp_comb0:
                    x = temp_comb0.split(',')
                    for ele in x:
                        all_comb[0].append(ele.split(" ")[0])
                else:
                    all_comb[0].append(comb[0].split(" ")[0])
            if comb[1] != '':
                temp_comb1 = comb[1]
                if ',' in temp_comb1:
                    x = temp_comb1.split(',')
                    for ele in x:
                        all_comb[1].append(ele)
                else:
                    all_comb[1].append(comb[1])
            if comb[2] != '':
                temp_comb2 = comb[2]
                if ',' in temp_comb2:
                    x = temp_comb2.split(',')
                    for ele in x:
                        if ele.split(" ")[0] not in ntd_to_aa_change_dict.keys():
                            all_comb[2].append(ele.split(" ")[0])
                else:
                    if temp_comb2.split(" ")[0] not in ntd_to_aa_change_dict.keys():
                        all_comb[2].append(temp_comb2.split(" ")[0])
    return all_comb



## ========================================================================================================================================================
##                                        Functions to match BarMap and promoter positions to TEM-1
## ========================================================================================================================================================



# Reverse complement function
def reverse_complement(seq):
    complement = str.maketrans("ATCGN", "TAGCN")
    return seq.translate(complement)[::-1]

# Mapping function from barmap to TEM1
def map_barmap_to_tem1(barmap, tem1_seq, label):
    mapping = {}
    rc_barmap = reverse_complement(barmap)
    start_pos = tem1_seq.find(rc_barmap)
    if start_pos == -1:
        return {}
    for i in range(len(barmap)):
        if label + "_" + str(i+1) not in mapping.keys():
            mapping[label + "_" + str(i+1)] = start_pos + len(barmap) - i
    return mapping

# Mapping function for promoter to TEM1
def map_promoter_to_tem1(seq, tem1_seq, label):
    mapping = {}
    start_pos = tem1_seq.find(seq)
    if start_pos == -1:
        return {}
    for i in range(len(seq)):
        if label + "_" + str(i+1) not in mapping.keys():
            mapping[label + "_" + str(i+1)] = start_pos + i + 1

    return mapping

# Extract numeric position from mutation string
def extract_number(s):
    match = re.search(r'(\d+)', s)
    if match:
        return int(match.group(1)) 
    else:
        None

def extract_first_and_last_base(s):
    """
    Extracts the first and last base from a string like "G99T", "-90T", or "G78-".
    The first and last bases can be a letter or a hyphen.

    Args:
        s: The input string.

    Returns:
        A tuple containing the first and last base, or None if no match is found.
    """
    match = re.search(r'^([A-Za-z-])\d+([A-Za-z-])$', s)
    if match:
        first_base = match.group(1)
        last_base = match.group(2)
        return (first_base, last_base)
    else:
        None


def map_mutations_to_tem1_preserve(cell, barmap_mapping, label, promoter_mapping):
    mapped_cell = []

    for i, innerlist in enumerate(cell):
        mapped_innerlist = []
        for indel_mut in innerlist:
            result = extract_first_and_last_base(indel_mut) or ('x','x')
            base1, base2 = result
            # print(base1)
            num = extract_number(indel_mut)
            if num is None or num>155:
                print("Num is none" + indel_mut)
                continue

            # Choose correct mapping
            if i < 3:
                key = f"{label}_{num}"
                mapped_value = barmap_mapping[key]
            else:
                key = f"promoter_region_{num}"
                mapped_value = promoter_mapping[key]

            if mapped_value is not None:
                mapped_innerlist.append(base1+str(mapped_value)+base2)
            else:
                print("Num is none 3" + indel)

        mapped_cell.append(mapped_innerlist)

    return mapped_cell


TEM1_seq = "TTCACCTCGAGGAATTCTAGAGGTACCCNNNNNNNNNNNNCGCGGAACCCCTATTTGTTTATTTTTCTAAATACATTCAAATATGTATCCGCTCATGAGACAATAACCCTGATAAATGCTTCAATAATATTGAAAAAGGAAGAGTATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTGTTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACGAGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAAGAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTATTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGAGTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGTGCTGCCATAACCATGAGTGATAACACTGCGGCCAACTTACTTCTGACAACGATCGGAGGACCGAAGGAGCTAACCGCTTTTTTGCACAACATGGGGGATCATGTAACTCGCCTTGATCGTTGGGAACCGGAGCTGAATGAAGCCATACCAAACGACGAGCGTGACACCACGATGCCTGTAGCAATGGCAACAACGTTGCGCAAACTATTAACTGGCGAACTACTTACTCTAGCTTCCCGGCAACAATTAATAGACTGGATGGAGGCGGATAAAGTTGCAGGACCACTTCTGCGCTCGGCCCTTCCGGCTGGCTGGTTTATTGCTGATAAATCTGGAGCCGGTGAGCGTGGGTCTCGCGGTATCATTGCAGCACTGGGGCCAGATGGTAAGCCCTCCCGTATCGTAGTTATCTACACGACGGGGAGTCAGGCAACTATGGATGAACGAAATAGACAGATCGCTGAGATAGGTGCCTC"
promoter_region = "CGCGGAACCCCTATTTGTTTATTTTTCTAAATACATTCAAATATGTATCCGCTCATGAGACAATAACCCTGATAAATGCTTCAATAATATTGAAAAAGGAAGAGTATGAGTATTC"
promoter_mapping = map_promoter_to_tem1(promoter_region, TEM1_seq, "promoter_region")


## ======================================================================================================================================================
##                                              Function to flatten Indels data in BarMap
## ======================================================================================================================================================



def collapsing_barmap(lst):
    results = []
    for arr in lst:
        for item in arr:
            results.append(item)

    return results
    


## =======================================================================================================================================================
##                                              Function to get dictionary of indels freq from BarMap data
## =======================================================================================================================================================



def get_indel_dictionary(barmap_df, barmap_indels_mut, reads):
    # print(barmap_df.loc[0:10])
    
    with_indels_mut_df = barmap_df[barmap_df["BarMap_indels_mut"].apply(lambda outer: any(len(inner) > 0 for inner in outer))]
    
    barmap_mapping = map_barmap_to_tem1(barmap_indels_mut, TEM1_seq, "BarMap_indels_mut")
    print(barmap_mapping)

    with_indels_mut_df["BarMap_indels_mut_mapped"] = with_indels_mut_df["BarMap_indels_mut"].apply(
            lambda cell: map_mutations_to_tem1_preserve(cell, barmap_mapping, "BarMap_indels_mut", promoter_mapping))

    with_indels_mut_df["BarMap_all_indel_mut_pos"] = with_indels_mut_df["BarMap_indels_mut_mapped"].apply(collapsing_barmap)
    with_indels_mut_df.reset_index(inplace = True, drop = True)

    indel_mut_position_list = [item for sublist in with_indels_mut_df['BarMap_all_indel_mut_pos'] for item in sublist]
    
    indel_mut_freq_percent = {}
    
    for ele in indel_mut_position_list:
        if ele not in indel_mut_freq_percent.keys():
            indel_mut_freq_percent[ele] = 1
        else:
            indel_mut_freq_percent[ele] += 1
    for key in indel_mut_freq_percent:
        indel_mut_freq_percent[key] = (indel_mut_freq_percent[key]/reads)*100

    return indel_mut_freq_percent
    
    
## ====================================================================================================================================================
##                                                                   Mapping nucleome to TEM-1 pos
## ====================================================================================================================================================    


# Reference sequences of PacBio data

nuc_rev = "GAGGCACCTATCTCAGCGATCTGTCTATTTCGTTCATCCATAGTTGCCTGACTCCCCGTCGTGTAGATAACTACGATACGGGAGGGCTTACCATCTGGCCCCAGTGCTGCAATGATACCGCGAGACCCACGCTCACCGGCTCCAGATTTATCAGCAATAAACCAGCCAGCCGGAAGGGCCGAGCGCAGAAGTGGTCCTGCAACTTTATCCGCCTCCATCCAGTCTATTAATTGTTGCCGGGAAGCTAGAGTAAGTAGTTCGCCAGTTAATAGTTTGCGCAACGTTGTTGCCATTGCTACAGGCATCGTGGTGTCACGCTCGTCGTTTGGTATGGCTTCATTCAGCTCCGGTTCCCAACGATCAAGGCGAGTTACATGATCCCCCATGTTGTGCAAAAAAGCGGTTAGCTCCTTCGGTCCTCCGATCGTTGTCAGAAGTAAGTTGGCCGCAGTGTTATCACTCATGGTTATGGCAGCACTGCATAATTCTCTTACTGTCATGCCATCCGTAAGATGCTTTTCTGTGACTGGTGAGTACTCAACCAAGTCATTCTGAGAATAGTGTATGCGGCGACCGAGTTGCTCTTGCCCGGCGTCAATACGGGATAATACCGCGCCACATAGCAGAACTTTAAAAGTGCTCATCATTGGAAAACGTTCTTCGGGGCGAAAACTCTCAAGGATCTTACCGCTGTTGAGATCCAGTTCGATGTAACCCACTCGTGCACCCAACTGATCTTCAGCATCTTTTACTTTCACCAGCGTTTCTGGGTGAGCAAAAACAGGAAGGCAAAATGCCGCAAAAAAGGGAATAAGGGCGACACGGAAATGTTGAATACTCATACTCTTCCTTTTTCAATATTATTGAAGCATTTATCAGGGTTATTGTCTCATGAGCGGATACATATTTGAATGTATTTAGAAAAATAAACAAATAGGGGTTCCGCG"
nuc_for = "CGCGGAACCCCTATTTGTTTATTTTTCTAAATACATTCAAATATGTATCCGCTCATGAGACAATAACCCTGATAAATGCTTCAATAATATTGAAAAAGGAAGAGTATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTGTTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACGAGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAAGAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTATTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGAGTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGTGCTGCCATAACCATGAGTGATAACACTGCGGCCAACTTACTTCTGACAACGATCGGAGGACCGAAGGAGCTAACCGCTTTTTTGCACAACATGGGGGATCATGTAACTCGCCTTGATCGTTGGGAACCGGAGCTGAATGAAGCCATACCAAACGACGAGCGTGACACCACGATGCCTGTAGCAATGGCAACAACGTTGCGCAAACTATTAACTGGCGAACTACTTACTCTAGCTTCCCGGCAACAATTAATAGACTGGATGGAGGCGGATAAAGTTGCAGGACCACTTCTGCGCTCGGCCCTTCCGGCTGGCTGGTTTATTGCTGATAAATCTGGAGCCGGTGAGCGTGGGTCTCGCGGTATCATTGCAGCACTGGGGCCAGATGGTAAGCCCTCCCGTATCGTAGTTATCTACACGACGGGGAGTCAGGCAACTATGGATGAACGAAATAGACAGATCGCTGAGATAGGTGCCTC"

for_mutation_dict = {"C115T": "Null", "C160T": "L21F", "C214A": "Q39K", "A304G": "M69V", "A304C": "M69L", "G306C": "M69I",
                    "G409A": "E104K", "C589A": "R164S", "C589T": "R164C", "G590A": "R164H", "T644C": "M182T", "G811A": "G238S",
                     "G814A": "E240K", "C826A": "R244S", "C826T": "R244C", "G827A": "R244H", "C887T": "T265M", "G917T": "R275L",
                     "G917A": "R275Q", "A919G": "N276D"
                    }
rev_mutation_dict = {"G833A": "Null", "G788A": "L21F", "G734T": "Q39K", "T644C": "M69V", "T644G": "M69L", "C642G": "M69I",
                    "C539T": "E104K", "G359T": "R164S", "G359A": "R164C", "C358T": "R164H", "A304G": "M182T", "C137T": "G238S",
                     "C134T": "E240K", "G122T": "R244S", "G122A": "R244C", "C121T": "R244H", "G61A": "T265M", "C31A": "R275L",
                     "C31T": "R275Q", "T29C": "N276D"
                    }
 
 
def get_extra_mutations_nuc(mapping, s):
    elements = ast.literal_eval(s)
    results = []
    for ele in elements:
        if mapping == "For":
            if ele not in for_mutation_dict.keys():
                results.append(ele)
        else:
            if ele not in rev_mutation_dict.keys():
                results.append(ele)

    return results
    
# Mapping function from barmap to TEM1
def map_nuc_rev_to_tem1(seq, tem1_seq):
    mapping = {}
    rc_seq = reverse_complement(seq)
    start_pos = tem1_seq.find(rc_seq)
    if start_pos == -1:
        return {}
    for i in range(len(seq)):
        if (i+1) not in mapping.keys():
            mapping[(i+1)] = start_pos + len(seq) - i
    return mapping

# Mapping function for promoter to TEM1
def map_nuc_for_to_tem1(seq, tem1_seq):
    mapping = {}
    start_pos = tem1_seq.find(seq)
    if start_pos == -1:
        return {}
    for i in range(len(seq)):
        if (i+1) not in mapping.keys():
            mapping[(i+1)] = start_pos + i + 1

    return mapping

def map_nuc_mutations_to_tem1(aln_mapping, lst):
    for_nuc_mapping = map_nuc_for_to_tem1(nuc_for, TEM1_seq)
    # print(for_nuc_mapping)
    rev_nuc_mapping = map_nuc_rev_to_tem1(nuc_rev, TEM1_seq)
    # elements = ast.literal_eval(lst)
    mapped_cell = []
    for ele in lst:
        num = extract_number(ele)
        result = extract_first_and_last_base(ele) or ('x','x')
        base1, base2 = result
        if num is None:
            continue

        if aln_mapping == "For":
            mapped_value = for_nuc_mapping[num]
        else:
            mapped_value = rev_nuc_mapping[num]

        if mapped_value is not None:
            mapped_cell.append(base1+str(mapped_value)+base2)
        else:
            print("Num is none 3" + indel)
    return mapped_cell
    
    
## =============================================================================================================================================
##                                              Flatten PacBio indel positions
## =============================================================================================================================================


def merging_nuc_indels(lst):
    results = []
    for arr in lst:
        for item in arr:
            results.append(item)

    return results
    
    
    
## ===============================================================================================================================================
##                                             Function to process PacBio data
## ===============================================================================================================================================



def process_pacbio_data(df, rev_df, illu_frq_df):


    nuc_mut_in_df = pd.concat([df, rev_df], ignore_index=True)

    nuc_mut_in_df.Insertions = nuc_mut_in_df.Insertions.apply(ast.literal_eval)
    nuc_mut_in_df.Deletions = nuc_mut_in_df.Deletions.apply(ast.literal_eval)

    nuc_mut_in_df["Extra_mutations"] = nuc_mut_in_df.apply(lambda row: get_extra_mutations_nuc(row["Mapping"], row["Mutations"]), axis = 1)

    nuc_mut_in_df["Ins_mapped"] = nuc_mut_in_df.apply(lambda row: map_nuc_mutations_to_tem1(row["Mapping"], row["Insertions"]), axis = 1)
    nuc_mut_in_df["Del_mapped"] = nuc_mut_in_df.apply(lambda row: map_nuc_mutations_to_tem1(row["Mapping"], row["Deletions"]), axis = 1)
    nuc_mut_in_df["Mut_mapped"] = nuc_mut_in_df.apply(lambda row: map_nuc_mutations_to_tem1(row["Mapping"], row["Extra_mutations"]), axis = 1)

    nuc_mut_in_df["Nuc_all_indels_mut_pos"] = nuc_mut_in_df.apply(lambda row: merging_nuc_indels([row['Ins_mapped'],
                                                                                        row['Del_mapped'], row['Mut_mapped']]), axis=1)
    


    ## Indel position frequency
    indel_mut_position_list = [item for sublist in nuc_mut_in_df['Nuc_all_indels_mut_pos'] for item in sublist]

    indel_mut_freq_in_percent = {}

    for ele in indel_mut_position_list:
        if ele not in indel_mut_freq_in_percent.keys():
            indel_mut_freq_in_percent[ele] = 1
        else:
            indel_mut_freq_in_percent[ele] += 1
    for key in indel_mut_freq_in_percent:
        indel_mut_freq_in_percent[key] = (indel_mut_freq_in_percent[key]/nuc_mut_in_df.shape[0])*100
        
    in_freq_df = pd.DataFrame(list(indel_mut_freq_in_percent.items()), columns=["Position", "Percent_frequency"])
    
    common_pos_in = pd.merge(illu_frq_df, in_freq_df, on="Position", how="inner")
    common_pos_in.rename(columns={"Percent_frequency_x": "Percent_illumina_barmap_freq",
                                  "Percent_frequency_y": "Percent_nucleome_freq"}, inplace=True)
                         
    # positions >145 are coding region positions
    positions = common_pos_in['Position'].str.extract(r'(\d+)')[0].astype(float).values
    mask = positions > 145
    common_pos_in = common_pos_in[mask]
    
    
    return nuc_mut_in_df, common_pos_in
    
    

## ============================================================================================================================================== 
##                                                     Each BarMap data processing
## ==============================================================================================================================================

barmap1_df = pd.read_csv("/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap1_expected_and_unexpected_reliable_mutations.txt", sep="\t")
barmap1_df["BarMap_indels_mut"] = barmap1_df.BarMap1_combinations.apply(get_ins_del_mut_123)
reads1 = barmap1_df.BarMap1_count.sum()

barmap2_df = pd.read_csv("/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap2_expected_and_unexpected_reliable_mutations.txt", sep="\t")
barmap1_df["BarMap_indels_mut"] = barmap1_df.BarMap1_combinations.apply(get_ins_del_mut_123)
reads2 = barmap2_df.BarMap2_count.sum()

barmap3_df = pd.read_csv("/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap3_expected_and_unexpected_reliable_mutations.txt", sep="\t")
barmap3_df["BarMap_indels_mut"] = barmap3_df.BarMap3_combinations.apply(get_ins_del_mut_123)
reads3 = barmap3_df.BarMap3_count.sum()

barmap4_df = pd.read_csv("/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap4_expected_and_unexpected_reliable_mutations.txt", sep="\t")
barmap4_df["BarMap_indels_mut"] = barmap4_df.BarMap4_combinations.apply(get_ins_del_mut_4)
reads4 = barmap4_df.BarMap4_count.sum()


BarMap1_indels_mut = "ATGTAACCCACTCGTGCACCCAACTGATCTTCAGCATCTTTTACTTTCACCAGCGTTTCTGGGTGAGCAAAAACAGGAAGGCAAAATGCCGCAAAAAAGGGAATAAGGGCGACACGGAAATGTTGAATACTCATACTCTTCCTTTTTCAATATT"
BarMap2_indels_mut = "CGTAAGATGCTTTTCTGTGACTGGTGAGTACTCAACCAAGTCATTCTGAGAATAGTGTATGCGGCGACCGAGTTGCTCTTGCCCGGCGTCAATACGGGATAATACCGCGCCACATAGCAGAACTTTAAAAGTGCTCATCATTGGAAAACGTTCTT"
BarMap3_indels_mut = "CAACGTTGTTGCCATTGCTACAGGCATCGTGGTGTCACGCTCGTCGTTTGGTATGGCTTCATTCAGCTCCGGTTCCCAACGATCAAGGCGAGTTACATGATCCCCCATGTTGTGCAAAAAAGCGGTTAGCTCCTTCGGTCCTCCGATCGTTGTCA"
BarMap4_indels_mut = "GAGGCACCTATCTCAGCGATCTGTCTATTTCGTTCATCCATAGTTGCCTGACTCCCCGTCGTGTAGATAACTACGATACGGGAGGGCTTACCATCTGGCCCCAGTGCTGCAATGATACCGCGAGACCCACGCTCACCGGCTCCAGATTTATCAGC"



## ================================================================================================================================================
##                                                      BarMap data indel freq analysis
## ================================================================================================================================================


indel_mut_freq1_percent = get_indel_dictionary(barmap1_df, BarMap1_indels_mut, reads1)

indel_mut_freq2_percent = get_indel_dictionary(barmap2_df, BarMap2_indels_mut, reads2)

indel_mut_freq3_percent = get_indel_dictionary(barmap3_df, BarMap3_indels_mut, reads3)

indel_mut_freq4_percent = get_indel_dictionary(barmap4_df, BarMap4_indels_mut, reads4)



# Combine all dictionaries into a list
comb_list = [indel_mut_freq1_percent, indel_mut_freq2_percent, indel_mut_freq3_percent, indel_mut_freq4_percent]

# Accumulate values and counts
accumulator = defaultdict(lambda: [0, 0])  # [sum, count]

for ele in comb_list:
    for key, value in ele.items():
        accumulator[key][0] += value
        accumulator[key][1] += 1

# Compute averages
averaged_freq_percent = {key: round((total / count), 7) for key, (total, count) in accumulator.items()}


illumina_freq_df = pd.DataFrame(list(averaged_freq_percent.items()), columns=["Position", "Percent_frequency"])


## ==================================================================================================================================================
##                                                              PacBio data
## ==================================================================================================================================================

## ======== Input Replicate1 data ===================

nuc_mut_in1_for_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_forward_In1.tsv",
                                sep="\t")
nuc_mut_in1_for_df["Mapping"] = "For"
nuc_mut_in1_rev_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_reverse_In1.tsv",
                                sep="\t")
nuc_mut_in1_rev_df["Mapping"] = "Rev"

nuc_mut_in1_df, common_pos_in1 = process_pacbio_data(nuc_mut_in1_for_df, nuc_mut_in1_rev_df, illumina_freq_df)

nuc_mut_in1_df.to_csv("/home/anamika/TEM1_project/Nucleome_analyses/Nucleome_In1_all_indels_mut_merged.tsv", sep="\t", index=False)

common_pos_in1.to_csv("/home/anamika/TEM1_project/Nucleome_analyses/Coding_illumina_corrected_mut_indels_freq_In1.tsv", sep="\t",
                     index=False)

## ============ Input Replicate2 data ===============

nuc_mut_in2_for_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_forward_In2.tsv",
                                sep="\t")
nuc_mut_in2_for_df["Mapping"] = "For"
nuc_mut_in2_rev_df = pd.read_csv("/home/anamika/TEM1_project/Nucleome_analyses/pacbio_TSVs/nucleome_tsv_reverse_In2.tsv",
                                sep="\t")
nuc_mut_in2_rev_df["Mapping"] = "Rev"

nuc_mut_in2_df, common_pos_in2 = process_pacbio_data(nuc_mut_in2_for_df, nuc_mut_in2_rev_df, illumina_freq_df)

nuc_mut_in2_df.to_csv("/home/anamika/TEM1_project/Nucleome_analyses/Nucleome_In2_all_indels_mut_merged.tsv", sep="\t", index=False)

common_pos_in2.to_csv("/home/anamika/TEM1_project/Nucleome_analyses/Coding_illumina_corrected_mut_indels_freq_In2.tsv", sep="\t",
                     index=False)



