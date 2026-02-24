import re
import csv

log_file_R1 = "/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_1_5prime_log_R1.txt"
log_file_R2 = "/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_1_5prime_log_R2.txt"
fastq_file1 = "/home/TEM1_landscape_data/20230214/Raw_data/SO-11075-A-Out-Amp-1_R1.fastq"
fastq_file2 = "/home/TEM1_landscape_data/20230214/Raw_data/SO-11075-A-Out-Amp-1_R2.fastq"
output_file = open("/home/TEM1_landscape_data/anamika/library_data/UMI_Out_Amp_1_5prime.tsv", 'w')

tsv_header_name = ['Read', 'UMI_Barcodes', 'UMI_Barcodes_ASCII_QS', 'Variant_Barcodes', 'Variant_Barcodes_ASCII_QS']
tsv_writer = csv.writer(output_file, delimiter='\t')
tsv_writer.writerow(tsv_header_name)


def extract_umi(fastq_file_name, log_file_name):
    with open(log_file_name, 'w') as log_file:
        with open(fastq_file_name, 'r') as fastq_file:
            content = fastq_file.readlines()
            fastq_file.close()
            for i in range(0, len(content), 4):
                if re.search(r'^..AAAATA', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][32:40].replace("\n", ''),
                                         content[i + 3][32:40].replace("\n", ''),
                                         content[i + 1][68:80].replace("\n", ''),
                                         content[i + 3][68:80].replace("\n", '')])
                    log_file.write("1st regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..AAATAG', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][31:39].replace("\n", ''),
                                         content[i + 3][31:39].replace("\n", ''),
                                         content[i + 1][67:79].replace("\n", ''),
                                         content[i + 3][67:79].replace("\n", '')])
                    log_file.write("2nd regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..AATAGG', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][30:38].replace("\n", ''),
                                         content[i + 3][30:38].replace("\n", ''),
                                         content[i + 1][66:78].replace("\n", ''),
                                         content[i + 3][66:78].replace("\n", '')])
                    log_file.write("3rd regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..ATAGGC', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][29:37].replace("\n", ''),
                                         content[i + 3][29:37].replace("\n", ''),
                                         content[i + 1][65:77].replace("\n", ''),
                                         content[i + 3][65:77].replace("\n", '')])
                    log_file.write("4th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..TAGGCG', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][28:36].replace("\n", ''),
                                         content[i + 3][28:36].replace("\n", ''),
                                         content[i + 1][64:76].replace("\n", ''),
                                         content[i + 3][64:76].replace("\n", '')])
                    log_file.write("5th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..AGGCGT', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][27:35].replace("\n", ''),
                                         content[i + 3][27:35].replace("\n", ''),
                                         content[i + 1][63:75].replace("\n", ''),
                                         content[i + 3][63:75].replace("\n", '')])
                    log_file.write("6th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..GGCGTA', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][26:34].replace("\n", ''),
                                         content[i + 3][26:34].replace("\n", ''),
                                         content[i + 1][62:74].replace("\n", ''),
                                         content[i + 3][62:74].replace("\n", '')])
                    log_file.write("7th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..GCGTAT', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][25:33].replace("\n", ''),
                                         content[i + 3][25:33].replace("\n", ''),
                                         content[i + 1][61:73].replace("\n", ''),
                                         content[i + 3][61:73].replace("\n", '')])
                    log_file.write("8th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..CGTATC', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][24:32].replace("\n", ''),
                                         content[i + 3][24:32].replace("\n", ''),
                                         content[i + 1][60:72].replace("\n", ''),
                                         content[i + 3][60:72].replace("\n", '')])
                    log_file.write("9th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^..GTATCA', content[i + 1]):
                    tsv_writer.writerow([content[i].replace("\n", ''),
                                         content[i + 1][23:31].replace("\n", ''),
                                         content[i + 3][23:31].replace("\n", ''),
                                         content[i + 1][59:71].replace("\n", ''),
                                         content[i + 3][59:71].replace("\n", '')])
                    log_file.write("10th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                else:
                    log_file.write("no regex matched for read " + str(i) + " >> " + content[i] + "\n")


extract_umi(fastq_file1, log_file_R1)
extract_umi(fastq_file2, log_file_R2)
output_file.close()
