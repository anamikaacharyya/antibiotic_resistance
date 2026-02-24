from glob import glob

filename = '/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_merged.tsv'

with open(filename, 'a') as singleFile:
    first_tsv = True
    for tsv in glob('/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_TSVs/*.tsv'):
        if tsv == filename:
            pass
        else:
            header = True
            for line in open(tsv, 'r'):
                if first_tsv and header:
                    singleFile.write(line)
                    first_tsv = False
                    header = False
                elif header:
                    header = False
                else:
                    singleFile.write(line)
    singleFile.close()
    
