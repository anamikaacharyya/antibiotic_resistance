import pandas as pd
import csv

input_file_df = pd.read_csv("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_barcode_JAligner_input.fa", sep='\t', header=None)
output_file1 = open("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_barcodes.tsv", 'w')
output_file2 = open("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_JAlignerInput.fa", 'w')

tsv_writer = csv.writer(output_file1, delimiter='\t')
rows = input_file_df.shape[0]
for i in range(rows):
    if input_file_df.loc[i, 1] == 1:
        tsv_writer.writerow([input_file_df.loc[i, 0], input_file_df.loc[i + 1, 0][28:40], input_file_df.loc[i + 2, 0][28:40]])
        output_file2.write(input_file_df.loc[i, 0] + '\n')
        output_file2.write(input_file_df.loc[i + 1, 0][40:] + '\n')
        output_file2.write(input_file_df.loc[i + 2, 0][40:] + '\n')
    elif input_file_df.loc[i, 1] == 2:
        tsv_writer.writerow([input_file_df.loc[i, 0], input_file_df.loc[i + 1, 0][27:39], input_file_df.loc[i + 2, 0][27:39]])
        output_file2.write(input_file_df.loc[i, 0] + '\n')
        output_file2.write(input_file_df.loc[i + 1, 0][39:] + '\n')
        output_file2.write(input_file_df.loc[i + 2, 0][39:] + '\n')
    elif input_file_df.loc[i, 1] == 3:
        tsv_writer.writerow([input_file_df.loc[i, 0], input_file_df.loc[i + 1, 0][26:38], input_file_df.loc[i + 2, 0][26:38]])
        output_file2.write(input_file_df.loc[i, 0] + '\n')
        output_file2.write(input_file_df.loc[i + 1, 0][38:] + '\n')
        output_file2.write(input_file_df.loc[i + 2, 0][38:] + '\n')
    elif input_file_df.loc[i, 1] == 4:
        tsv_writer.writerow([input_file_df.loc[i, 0], input_file_df.loc[i + 1, 0][25:37], input_file_df.loc[i + 2, 0][25:37]])
        output_file2.write(input_file_df.loc[i, 0] + '\n')
        output_file2.write(input_file_df.loc[i + 1, 0][37:] + '\n')
        output_file2.write(input_file_df.loc[i + 2, 0][37:] + '\n')
    elif input_file_df.loc[i, 1] == 5:
        tsv_writer.writerow([input_file_df.loc[i, 0], input_file_df.loc[i + 1, 0][24:36], input_file_df.loc[i + 2, 0][24:36]])
        output_file2.write(input_file_df.loc[i, 0] + '\n')
        output_file2.write(input_file_df.loc[i + 1, 0][36:] + '\n')
        output_file2.write(input_file_df.loc[i + 2, 0][36:] + '\n')
    elif input_file_df.loc[i, 1] == 6:
        tsv_writer.writerow([input_file_df.loc[i, 0], input_file_df.loc[i + 1, 0][23:35],  input_file_df.loc[i + 2, 0][23:35]])
        output_file2.write(input_file_df.loc[i, 0] + '\n')
        output_file2.write(input_file_df.loc[i + 1, 0][35:] + '\n')
        output_file2.write(input_file_df.loc[i + 2, 0][35:] + '\n')
input_file_df.close()
output_file1.close()
output_file2.close()
