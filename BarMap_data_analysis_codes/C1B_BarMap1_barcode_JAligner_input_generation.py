import re
import csv

log_file_R1 = "/home/TEM1_landscape_data/anamika/BarMap1_barcode_alignment_log_R1.txt"
log_file_R2 = "/home/TEM1_landscape_data/anamika/BarMap1_barcode_alignment_log_R2.txt"
fastq_file1 = "/home/TEM1_landscape_data/20221216/SO_11075_Rawdata/SO_11075_A_BarMap1_R1.fq"
fastq_file2 = "/home/TEM1_landscape_data/20221216/SO_11075_Rawdata/SO_11075_A_BarMap1_R2.fq"
output_file = open("/home/TEM1_landscape_data/anamika/BarMap1_barcode_JAligner_input.fa", 'w')


def write_ref(ref_file):
    with open("/home/TEM1_landscape_data/anamika/BarMap1_barcode_ref.fa", 'r') as input1:
        content = input1.readlines()
        ref1_seq = content[1]
        # refRegex = re.compile(r'A*CCTCG')
        # print(content[0])
        output_file.write(content[0])
        # print(ref1_seq[:155] + '\n')
        output_file.write(ref1_seq[:155] + '\n' + '\n')


tsv_header_name = ['Read', 'Start_position']
tsv_writer = csv.writer(output_file, delimiter='\t')
tsv_writer.writerow(tsv_header_name)


def segregate_barcode_reads(fastq_file_name, log_file_name):
    with open(log_file_name, 'w') as log_file:
        with open(fastq_file_name, 'r') as fastq_file:
            content = fastq_file.readlines()
            fastq_file.close()
            for i in range(0, len(content), 4):
                if re.search(r'^.TCACCT', content[i + 1]):
                    tsv_writer.writerow(['>' + content[i].replace("\n", ''), 1])
                    tsv_writer.writerow([content[i + 1].replace("\n", ''), 0])
                    tsv_writer.writerow([content[i + 3].replace("\n", ''), 0])
                    log_file.write("1st regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^.CACCTC', content[i + 1]):
                    tsv_writer.writerow(['>' + content[i].replace("\n", ''), 2])
                    tsv_writer.writerow([content[i + 1].replace("\n", ''), 0])
                    tsv_writer.writerow([content[i + 3].replace("\n", ''), 0])
                    log_file.write("2nd regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^.ACCTCG', content[i + 1]):
                    tsv_writer.writerow(['>' + content[i].replace("\n", ''), 3])
                    tsv_writer.writerow([content[i + 1].replace("\n", ''), 0])
                    tsv_writer.writerow([content[i + 3].replace("\n", ''), 0])
                    log_file.write("3rd regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^.CCTCGA', content[i + 1]):
                    tsv_writer.writerow(['>' + content[i].replace("\n", ''), 4])
                    tsv_writer.writerow([content[i + 1].replace("\n", ''), 0])
                    tsv_writer.writerow([content[i + 3].replace("\n", ''), 0])
                    log_file.write("4th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^.CTCGAG', content[i + 1]):
                    tsv_writer.writerow(['>' + content[i].replace("\n", ''), 5])
                    tsv_writer.writerow([content[i + 1].replace("\n", ''), 0])
                    tsv_writer.writerow([content[i + 3].replace("\n", ''), 0])
                    log_file.write("5th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                elif re.search(r'^.TCGAGG', content[i + 1]):
                    tsv_writer.writerow(['>' + content[i].replace("\n", ''), 6])
                    tsv_writer.writerow([content[i + 1].replace("\n", ''), 0])
                    tsv_writer.writerow([content[i + 3].replace("\n", ''), 0])
                    log_file.write("6th regex matched for read " + str(i) + " >> " + content[i] + "\n")

                else:
                    log_file.write("no regex matched for read " + str(i) + " >> " + content[i] + "\n")


segregate_barcode_reads(fastq_file1, log_file_R1)
segregate_barcode_reads(fastq_file2, log_file_R2)
output_file.close()
