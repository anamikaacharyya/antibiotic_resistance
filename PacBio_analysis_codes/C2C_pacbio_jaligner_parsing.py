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


def parse_aligned_block(line1, line3):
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
    
    for i in range(len(min(dna_ref, dna_seq))):
        if dna_ref[i] == dna_seq[i]:
            base_position += 1
            seq_index += 1
            pass
        elif dna_ref[i] == '-':
            dna_base_change_insertion.append((dna_ref[i], dna_seq[i], base_position))
            seq_index += 1
        elif dna_seq[i] == '-':
            dna_base_change_deletion.append((dna_ref[i], dna_seq[i], base_position))
            base_position += 1
        else:
            dna_base_change_mutation.append((dna_ref[i], dna_seq[i], base_position))
            mutation_positions.append(base_position)
            base_position += 1
            seq_index += 1

    dna_base_change_insertion = [[i for i, j, k in dna_base_change_insertion],
                                 [j for i, j, k in dna_base_change_insertion],
                                 [k for i, j, k in dna_base_change_insertion]]
    dna_base_change_deletion = [[i for i, j, k in dna_base_change_deletion],
                                [j for i, j, k in dna_base_change_deletion],
                                [k for i, j, k in dna_base_change_deletion]]
    dna_base_change_mutation = [[i for i, j, k in dna_base_change_mutation],
                                [j for i, j, k in dna_base_change_mutation],
                                [k for i, j, k in dna_base_change_mutation]]

    insertions = []
    deletions = []
    mutations = []
    barcode = [] ## ** When processing barcode part of the fastq file. Otherwise comment out this line. (Follow ** for same logic)
    for i in range(len(dna_base_change_insertion[0])):
        insertions.append(dna_base_change_insertion[0][i] + str(dna_base_change_insertion[2][i]) +
                          dna_base_change_insertion[1][i])
    for i in range(len(dna_base_change_deletion[0])):
        deletions.append(dna_base_change_deletion[0][i] + str(dna_base_change_deletion[2][i]) +
                         dna_base_change_deletion[1][i])
    for i in range(len(dna_base_change_mutation[0])):
        mutations.append(dna_base_change_mutation[0][i] + str(dna_base_change_mutation[2][i]) +
                         dna_base_change_mutation[1][i])
        if dna_base_change_mutation[0][i] == "N":   ## **
            barcode.append(dna_base_change_mutation[1][i]) ## **
    
    return barcode, insertions, deletions, mutations   ## ** Else only return ins, del and mut.


def process(file_name, output_file_handle, read, print_header):
    aligned_file = open(file_name)
    lines = aligned_file.readlines()
    aligned_file.close()
    seq1_name = lines[0].split(': ')[1].strip()
    seq2_name = read
    length1 = int(lines[2].split(': ')[1].strip())
    length2 = int(lines[3].split(': ')[1].strip())
    matrix = lines[4].split(': ')[1].strip()
    gap_open = float(lines[5].split(': ')[1].strip())
    gap_extend = float(lines[6].split(': ')[1].strip())
    length = int(lines[7].split(': ')[1].strip())
    identity_value_percent = lines[8].split(': ')[1].strip()
    identity_value = identity_value_percent.split('/')[0].strip()
    identity_percent = float(identity_value_percent.split('(')[1].split('%')[0].strip())


    all_insertions = []
    all_deletions = []
    all_mutations = []
    bar = []  ## **
    dfs = pd.DataFrame()
    dfs['Read'] = [seq2_name]

    cursor = 13
    block_number = 1
    while (cursor + 2) < len(lines):
        print("Parsing block number: " + str(block_number))
        res = parse_aligned_block(lines[cursor], lines[cursor + 2])
        cursor += 4
        block_number += 1
        if res == 0:
            print("xyz")
        else:
            s, a, b, c = res  ## ** Else only pass a, b, c.
            # print("Insertions: " + str(a))
            # print("Deletions: " + str(b))
            # print("Mutations: " + str(c))
            all_insertions += a
            all_deletions += b
            all_mutations += c
            bar += s  ## **


    result_bar = ''.join(bar) ## **

    dfs['Barcode'] = str(result_bar)  ## **
    dfs['Insertions'] = str(all_insertions)
    dfs['Deletions'] = str(all_deletions)
    dfs['Mutations'] = str(all_mutations)
    

    dfs = dfs.replace('\n', ' ', regex=True)
    #print(dfs)
    dfs.to_csv(output_file_handle, sep='\t', index=False, header=print_header)


def main():
    output_file = open("/home/anamika/TEM1_project/test_parsing_tsv.tsv", 'w')
    process("/home/anamika/TEM1_project/test_parsing.txt", output_file, "test@m54328U_241105_224229/33031615/ccs", print_header = True)


if __name__ == "__main__":
    main()