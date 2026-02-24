import re
import csv
import pandas as pd


# =====================  Forward reads excluding barcodes for JAligner input  ============================================


### TTCACCTCGAGGAATTCTAGAGGTACCCNNNNNNNNNNNN is the forward barcode region


# outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/forward_pacbio_reads_excluding_barcode_In1.fa", 'w')
outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/forward_pacbio_reads_excluding_barcode_In2.fa", 'w')

# with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-1stAmplicon_In1.fastq", 'r') as fastq_file:
with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-2ndAmplicon_In2.fastq", 'r') as fastq_file:
    content = fastq_file.readlines()
    fastq_file.close()
for i in range(0, len(content), 4):
    if (i+1) < len(content):   
        if re.search(r'^.TCACCT', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.CACCTC', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.ACCTCG', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.CCTCGA', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.CTCGAG', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.TCGAGG', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.CGAGGA', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.GAGGAA', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.AGGAAT', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
        elif re.search(r'^.GGAATT', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                start_index = match.start()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][start_index:])
outfile.close()


# =====================  Reverse reads excluding barcodes for JAligner input  ============================================

#####GAGGCACCTATCTCAG is the regular expression of reverse reads

# outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/reverse_pacbio_reads_excluding_barcode_In1.fa", 'w')
outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/reverse_pacbio_reads_excluding_barcode_In2.fa", 'w')

# with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-1stAmplicon_In1.fastq", 'r') as fastq_file:
with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-2ndAmplicon_In2.fastq", 'r') as fastq_file:
    content = fastq_file.readlines()
    fastq_file.close()
for i in range(0, len(content), 4):
    if (i+1) < len(content):
        if re.search(r'^.AGGCAC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.GGCACC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.GCACCT', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.CACCTA', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.ACCTAT', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.CCTATC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.CTATCT', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.TATCTC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.ATCTCA', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
        elif re.search(r'^.TCTCAG', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                end_index = match.end()
                outfile.write(">" + content[i])
                outfile.write(content[i+1][:end_index] + "\n")
outfile.close()