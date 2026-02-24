import pandas as pd

input_file = "/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Cef_2_data/UMI_Out_Cef_2_5prime_qs.tsv"
mini_file = "/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Cef_2_data/UMI_Out_Cef_2_5prime_mini.tsv"
variant_to_umis_out = open("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Cef_2_data/UMI_Out_Cef_2_5prime_oneVariant_to_manyUMIs.txt", 'w')

input_df = pd.read_csv(input_file, sep='\t')
input_df.drop(['Read', 'UMI_ASCII_QS', 'VB_ASCII_QS', 'Insertions', 'Deletions', 'Mutations'], axis=1, inplace=True)
input_df.to_csv(mini_file, sep='\t', index=False, header=False)

f = open(mini_file, 'r')
lines = f.readlines()
total_lines = 0
variant_to_umi = {}
line_counter = 0

for i in lines:
    total_lines += 1
    line_counter += 1
    if (line_counter % 100000) == 0:
        print("Line counter: " + str(line_counter))

    x = i.strip().split('\t')
 
    if len(x) == 2:
        if x[1] not in variant_to_umi.keys():
            variant_to_umi[x[1]] = {}
        if x[0] not in variant_to_umi[x[1]].keys():
            variant_to_umi[x[1]][x[0]] = 1
        else:
            variant_to_umi[x[1]][x[0]] += 1
        
for key, value in variant_to_umi.items():
    list_with_N = []
    list_without_N = []
    for key1, value1 in value.items():
        if 'N' in key1:
            list_with_N.append(key1)
        else:
            list_without_N.append(key1)

    for l1 in list_with_N:
        for l2 in list_without_N:
            i = 0
            while i < len(l1):
                if l1[i] != 'N' and l1[i] != l2[i]:
                    break
                i += 1
            if i == len(l1):
                # variants_to_umi[key][l2] += variants_to_umi[key][l1]
                del variant_to_umi[key][l1]
                break

variant_to_umis_string = ''
total_variant_to_umis = 0
for key, value in variant_to_umi.items():
    if len(value) > 1:
        count = 0
        variants = ''
        for key1, value1 in value.items():
            variants += key1 + ':' + str(value1) + ','
            count += value1
        variant_to_umis_string += key + '\t' + str(len(value)) + '\t' + str(count) + '\t' + variants[:-1] + '\n'
        total_variant_to_umis += count
    else:
       pass
variant_to_umis_out.write(variant_to_umis_string)
