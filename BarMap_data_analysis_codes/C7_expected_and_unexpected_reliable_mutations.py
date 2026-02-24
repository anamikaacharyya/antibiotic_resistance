import csv

#input_file = open("D:/python_codes/epistasis_codes/test_BarMap1.tsv", 'r')
#output_file = open("D:/python_codes/epistasis_codes/exp_unexp_reliable.txt", 'w')


input_file = open("/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap1_mapped_tsv.tsv", 'r')
output_file = open(
    "/home/TEM1_landscape_data/anamika/BarMap_data/final_results/BarMap1_expected_and_unexpected_reliable_mutations.txt",
    'w')


def print_dictionary(dictionary):
    for key, value in dictionary.items():
        print(key + ":")
        for key1, value1 in value.items():
            print("\t" + key1 + " : " + str(value1))


tsv_reader = csv.reader(input_file, delimiter='\t')
next(tsv_reader)
data = list(tsv_reader)
score_refined_dictionary = {}
avg_dictionary = {}
delimiter = "_#_"


def get_ins_and_mut_avg_score(ins_mut):
    if ins_mut != '':
        entries = ins_mut.split(', ')
        for entry in entries:
            x = entry.strip("'").split(' ')
            change = x[0]
            score = int(x[1])
            if change not in avg_dictionary[barcode].keys():
                avg_dictionary[barcode][change] = (score, 1)
            else:
                existing_score = avg_dictionary[barcode][change]
                avg_dictionary[barcode][change] = (existing_score[0] + score, existing_score[1] + 1)
    return avg_dictionary


def get_score_refined_dictionary_key(type):
    key = ''
    if type != '':
        entries = type.split(', ')
        for entry in entries:
            x = entry.strip("'").split(' ')
            change = x[0]
            avg_score = avg_dictionary[barcode][change][0] / avg_dictionary[barcode][change][1]
            if avg_score > 20:
                key += change + " " + str(round(avg_score, 2)) + ","
    return key


for line in data:

    insertions = line[1][1:-1]
    deletions = line[2][1:-1]
    mutations = line[3][1:-1]
    prom_insertions = line[4][1:-1]
    prom_deletions = line[5][1:-1]
    prom_mutations = line[6][1:-1]
    barcode = line[7]

    if barcode not in avg_dictionary.keys():
        avg_dictionary[barcode] = {}
    get_ins_and_mut_avg_score(insertions)
    get_ins_and_mut_avg_score(mutations)
    get_ins_and_mut_avg_score(prom_insertions)
    get_ins_and_mut_avg_score(prom_mutations)

for line in data:

    insertions = line[1][1:-1]
    deletions = line[2][1:-1]
    mutations = line[3][1:-1]
    prom_insertions = line[4][1:-1]
    prom_deletions = line[5][1:-1]
    prom_mutations = line[6][1:-1]
    barcode = line[7]
    key = ''

    if barcode not in score_refined_dictionary.keys():
        score_refined_dictionary[barcode] = {}

    key = get_score_refined_dictionary_key(insertions)
    key = key.strip(',')
    key += delimiter

    if deletions != '':
        entries = deletions.split(', ')
        for entry in entries:
            x = entry.strip("'")
            key += x + ","
    key = key.strip(',')
    key += delimiter

    if mutations != '':
        entries = mutations.split(', ')
        for entry in entries:
            mut_num = entry.strip("'").split(' ')
            change = mut_num[0]
            avg_score = avg_dictionary[barcode][change][0] / avg_dictionary[barcode][change][1]
            if avg_score > 20 or change == "G26T" or change == "G80A" or change == "G125A":
                key += change + " " + str(round(avg_score, 2)) + ","
    key = key.strip(',')
    key += delimiter

    key += get_score_refined_dictionary_key(prom_insertions)
    key = key.strip(',')
    key += delimiter

    if prom_deletions != '':
        entries = prom_deletions.split(', ')
        for entry in entries:
            x = entry.strip("'")
            key += x + ","
    key = key.strip(',')
    key += delimiter

    key += get_score_refined_dictionary_key(prom_mutations)
    key = key.strip(',')

    if key.count(delimiter) * len(delimiter) == len(key):
        key = '+'

    if key not in score_refined_dictionary[barcode].keys():
        score_refined_dictionary[barcode][key] = 1
    else:
        score_refined_dictionary[barcode][key] += 1

for barcode, combinations in score_refined_dictionary.items():
    for combination, count in list(combinations.items()):
        if combination != '+' and count < 5:
            key = ''
            segments = combination.split(delimiter)
            for i in range(len(segments)):
                segment = segments[i]
                if segment != '':
                    changes = segment.split(',')
                    for element in changes:
                        if element.startswith("G26T ") or element.startswith("G80A ") or element.startswith("G125A "):
                            key += element + ","
                key = key.strip(',')
                if i != len(segments) - 1:
                    key += delimiter
            if key.count(delimiter) * len(delimiter) == len(key):
                key = '+'
            if key != combination:
                if key not in score_refined_dictionary[barcode].keys():
                    score_refined_dictionary[barcode][key] = count
                else:
                    score_refined_dictionary[barcode][key] += count
                del score_refined_dictionary[barcode][combination]

output_file_string = ''
for key, value in score_refined_dictionary.items():
    count = 0
    variants = ''
    for key1, value1 in value.items():
        count += value1
    for key1, value1 in value.items():
        percent = (value1 / count)
        variants += str(key1) + ':' + str(value1) + ' ' + str(round(percent, 5)) + '||'
    variants = variants.strip('||')
    output_file_string += key + '\t' + str(count) + '\t' + variants + '\n'

# print_dictionary(avg_dictionary)
# print_dictionary(score_refined_dictionary)
output_file.write(output_file_string)
