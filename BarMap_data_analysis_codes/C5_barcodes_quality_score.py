import csv

output_file = open("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_barcodes_qs.tsv", 'w')
tsv_writer = csv.writer(output_file, delimiter='\t')

qual_score = {'!': 0, '"': 1, '#': 2, '$': 3, '%': 4, '&': 5, '\'': 6, '(': 7, ')': 8, '*': 9, '+': 10, ',': 11,
              '-': 12, '.': 13, '/': 14, '0': 15, '1': 16, '2': 17, '3': 18, '4': 19, '5': 20, '6': 21, '7': 22,
              '8': 23, '9': 24, ':': 25, ';': 26, '<': 27, '=': 28, '>': 29, '?': 30, '@': 31, 'A': 32, 'B': 33,
              'C': 34, 'D': 35, 'E': 36, 'F': 37, 'G': 38, 'H': 39, 'I': 40}

with open("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_barcodes.tsv") as input_file:
    tsv_file = csv.reader(input_file, delimiter='\t')
    qs = []
    for i in tsv_file:
        for j in range(len(i[2])):
            dictionary_key = i[2][j]
            qs.append(qual_score.get(dictionary_key))
        tsv_writer.writerow([i[0], i[1], qs])
        qs = []
