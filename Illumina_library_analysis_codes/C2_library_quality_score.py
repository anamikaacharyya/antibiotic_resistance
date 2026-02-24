import csv

output_file = open("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_1_data/UMI_Out_Amp_1_5prime_qs.tsv", 'w')
tsv_writer = csv.writer(output_file, delimiter='\t')

qual_score = {'!': 0, '"': 1, '#': 2, '$': 3, '%': 4, '&': 5, '\'': 6, '(': 7, ')': 8, '*': 9, '+': 10, ',': 11,
              '-': 12, '.': 13, '/': 14, '0': 15, '1': 16, '2': 17, '3': 18, '4': 19, '5': 20, '6': 21, '7': 22,
              '8': 23, '9': 24, ':': 25, ';': 26, '<': 27, '=': 28, '>': 29, '?': 30, '@': 31, 'A': 32, 'B': 33,
              'C': 34, 'D': 35, 'E': 36, 'F': 37, 'G': 38, 'H': 39, 'I': 40}

with open("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_1_data/UMI_Out_Amp_1_5prime.tsv") as input_file:
    tsv_file = csv.reader(input_file, delimiter='\t')
    next(tsv_file)
    qs1 = []
    qs2 = []
    for i in tsv_file:
        for j in range(len(i[2])):
            dictionary_key1 = i[2][j]
            qs1.append(qual_score.get(dictionary_key1))
        for k in range(len(i[4])):
            dictionary_key2 = i[4][k]
            qs2.append(qual_score.get(dictionary_key2))
        tsv_writer.writerow([i[0], i[1], qs1, i[3], qs2])
        qs1 = []
        qs2 = []
