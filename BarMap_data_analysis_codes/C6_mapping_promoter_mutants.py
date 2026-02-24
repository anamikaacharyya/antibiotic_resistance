import pandas as pd

'''mutant_file = "E:/python_codes/epistasis_codes/test_mapping.tsv"
promoter_file = "E:/python_codes/epistasis_codes/test_mapping2.tsv"
mapped_file = "E:/python_codes/epistasis_codes/BarMap1_mapped_tsv2.tsv"
outfile = open("E:/python_codes/epistasis_codes/out_map.txt", 'w')'''

mutant_file = "/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_mutant_merged.tsv"
#promoter_file = "/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_merged.tsv"
barcode_file = "/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_barcodes_qs.tsv"
mapped_file = "/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap4_mapped_tsv2.tsv"

mutant_df = pd.read_csv(mutant_file, sep='\t')
mutant_df['Read'] = mutant_df['Read'].apply(lambda x: str(x).split(' ')[0])
#promoter_df = pd.read_csv(promoter_file, sep='\t')
#promoter_df['Read'] = promoter_df['Read'].apply(lambda x: str(x).split(' ')[0])
barcode_df = pd.read_csv(barcode_file, sep='\t')
barcode_df['Read'] = barcode_df['Read'].apply(lambda x: str(x).split(' ')[0])
#mapped_df = pd.read_csv(mapped_file, sep='\t')
output_df = pd.merge(mutant_df, barcode_df, on=['Read'])
output_df.to_csv(mapped_file, sep='\t', index=False)
