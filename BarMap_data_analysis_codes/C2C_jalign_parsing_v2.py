import pandas as pd


def get_length_and_seq(line):
    parts = line.strip().split(' ')
    if len(parts) < 4:
        return 0, 0
    len1 = 0
    index_len1 = 0
    for i in range(1, len(parts)):
        if parts[i] != '':
            len1 = int(parts[i])
            index_len1 = i
            break
    len2 = int(parts[-1])
    dna = ""
    for i in range(index_len1 + 1, len(parts)):
        if parts[i] != '':
            dna = parts[i]
            break
    return len1, len2, dna


def parse_aligned_block(line1, line3, qs):
    len11, len12, dna_ref = get_length_and_seq(line1)
    # print("DNA_REF: " + dna_ref)
    len31, len32, dna_seq = get_length_and_seq(line3)
    # print("DNA_SEQ: " + dna_seq)
    base_position = len11
    seq_index = len31 - 1
    dna_base_change_insertion = []
    dna_base_change_deletion = []
    dna_base_change_mutation = []
    mutation_positions = []
    qual_score = {'!': 0, '"': 1, '#': 2, '$': 3, '%': 4, '&': 5, '\'': 6, '(': 7, ')': 8, '*': 9, '+': 10, ',': 11,
                  '-': 12, '.': 13, '/': 14, '0': 15, '1': 16, '2': 17, '3': 18, '4': 19, '5': 20, '6': 21, '7': 22,
                  '8': 23, '9': 24, ':': 25, ';': 26, '<': 27, '=': 28, '>': 29, '?': 30, '@': 31, 'A': 32, 'B': 33,
                  'C': 34, 'D': 35, 'E': 36, 'F': 37, 'G': 38, 'H': 39, 'I': 40}
    for i in range(len(min(dna_ref, dna_seq))):
        if dna_ref[i] == dna_seq[i]:
            base_position += 1
            seq_index += 1
            pass
        elif dna_ref[i] == '-':
            if qs[seq_index] in qual_score.keys():
                dna_base_change_insertion.append((dna_ref[i], dna_seq[i], base_position, qual_score[qs[seq_index]]))
            seq_index += 1
        elif dna_seq[i] == '-':
            dna_base_change_deletion.append((dna_ref[i], dna_seq[i], base_position))
            base_position += 1
        else:
            if qs[seq_index] in qual_score.keys():
                dna_base_change_mutation.append((dna_ref[i], dna_seq[i], base_position, qual_score[qs[seq_index]]))
            mutation_positions.append(base_position)
            base_position += 1
            seq_index += 1

    dna_base_change_insertion = [[i for i, j, k, l in dna_base_change_insertion],
                                 [j for i, j, k, l in dna_base_change_insertion],
                                 [k for i, j, k, l in dna_base_change_insertion],
                                 [l for i, j, k, l in dna_base_change_insertion]]
    dna_base_change_deletion = [[i for i, j, k in dna_base_change_deletion],
                                [j for i, j, k in dna_base_change_deletion],
                                [k for i, j, k in dna_base_change_deletion]]
    dna_base_change_mutation = [[i for i, j, k, l in dna_base_change_mutation],
                                [j for i, j, k, l in dna_base_change_mutation],
                                [k for i, j, k, l in dna_base_change_mutation],
                                [l for i, j, k, l in dna_base_change_mutation]]

    for i in range(len(dna_base_change_insertion[3])):
        if dna_base_change_insertion[3][i] in qual_score.keys():
            dna_base_change_insertion[3][i] = qual_score.get(dna_base_change_insertion[3][i])
    for i in range(len(dna_base_change_mutation[3])):
        if dna_base_change_mutation[3][i] in qual_score.keys():
            dna_base_change_mutation[3][i] = qual_score.get(dna_base_change_mutation[3][i])
    insertions = []
    deletions = []
    mutations = []
    for i in range(len(dna_base_change_insertion[0])):
        insertions.append(dna_base_change_insertion[0][i] + str(dna_base_change_insertion[2][i]) +
                          dna_base_change_insertion[1][i] + ' ' + str(dna_base_change_insertion[3][i]))
    for i in range(len(dna_base_change_deletion[0])):
        deletions.append(dna_base_change_deletion[0][i] + str(dna_base_change_deletion[2][i]) +
                         dna_base_change_deletion[1][i])
    for i in range(len(dna_base_change_mutation[0])):
        mutations.append(dna_base_change_mutation[0][i] + str(dna_base_change_mutation[2][i]) +
                         dna_base_change_mutation[1][i] + ' ' + str(dna_base_change_mutation[3][i]))

    return insertions, deletions, mutations


def process(file_name, output_file_handle, read, print_header, qs):
    aligned_file = open(file_name)
    lines = aligned_file.readlines()
    aligned_file.close()
    seq1_name = lines[0].split(': ')[1].strip()
    seq2_name = read
    # seq2_name = lines[1].split(': ')[1].strip()
    length1 = int(lines[2].split(': ')[1].strip())
    length2 = int(lines[3].split(': ')[1].strip())
    matrix = lines[4].split(': ')[1].strip()
    gap_open = float(lines[5].split(': ')[1].strip())
    gap_extend = float(lines[6].split(': ')[1].strip())
    length = int(lines[7].split(': ')[1].strip())
    identity_value_percent = lines[8].split(': ')[1].strip()
    identity_value = identity_value_percent.split('/')[0].strip()
    identity_percent = float(identity_value_percent.split('(')[1].split('%')[0].strip())

    if identity_percent >= float(90.00):
        all_insertions = []
        all_deletions = []
        all_mutations = []
        dfs = pd.DataFrame()
        dfs['Read'] = [seq2_name]

        cursor = 13
        while (cursor + 2) < len(lines):
            res = parse_aligned_block(lines[cursor], lines[cursor + 2], qs)
            cursor += 4
            if res == 0:
                print("xyz")
            else:
                a, b, c = res
                #print("Insertions: " + str(a))
                #print("Deletions: " + str(b))
                #print("Mutations: " + str(c))
                all_insertions += a
                all_deletions += b
                all_mutations += c

    # total_mutations = no_of_mutations1 + no_of_mutations2 + no_of_mutations3

    # dfs['total_mutations'] = [total_mutations]
        dfs['Insertions'] = str(all_insertions)
        dfs['Deletions'] = str(all_deletions)
        dfs['Mutations'] = str(all_mutations)
    # print(dfs)
    # df = pd.DataFrame(dfs.items(), columns=['Read', ''])
        dfs = dfs.replace('\n', ' ', regex=True)
        #print(dfs)
        dfs.to_csv(output_file_handle, sep='\t', index=False, header=print_header)
    else:
        pass
    
def main():
    output_file = open("D:/python_codes/epistasis_codes/parsed.tsv", 'w')
    qs = "FFFF:FFFFFF:FFFFFFFF:F:FFF,FFFFFFFFFFF:FFFFFFFFFFFFFFF,FFFFFFF:FFF:FFFFFF:FF:FFFFFFF:FFFFF:FFFFF'FFFFFF:FFF,F:FFFFFFFFFFFFFFFFFFFFF:F,FF:F,FFFFFF,FFFF"
    process("D:/python_codes/epistasis_codes/aligned_3.fa", output_file, qs)


if __name__ == "__main__":
    main()
