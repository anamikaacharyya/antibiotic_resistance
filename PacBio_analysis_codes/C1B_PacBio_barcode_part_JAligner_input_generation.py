import re
import csv
import pandas as pd

# ========================================= Forward barcode JAligner input generation ===================================

# outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_input/forward_barcode_In1.fa",'w')
outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_input/forward_barcode_In2.fa",'w')

# with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-1stAmplicon_In1.fastq", 'r') as fastq_file:
with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-2ndAmplicon_In2.fastq", 'r') as fastq_file:
    content = fastq_file.readlines()
    fastq_file.close()
for i in range(0, len(content), 4):
    if (i+1) < len(content) and len(content[i+1])>980:   
        if re.search(r'^.TCACCT', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.CACCTC', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.ACCTCG', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.CCTCGA', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.CTCGAG', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
               outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.TCGAGG', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.CGAGGA', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.GAGGAA', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
               outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.AGGAAT', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
                outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
        elif re.search(r'^.GGAATT', content[i + 1]):
            match = re.search(r"\B.....AACCCCT.", content[i+1])
            if match:
               outfile.write(">" + content[i].strip() + "\n" + content[i+1][:70] + "\n")
outfile.close()




# ========================================= Reverse barcode JAligner input generation ==================================

# outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_input/reverse_barcode_In1.fa",'w')
outfile = open("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_input/reverse_barcode_In2.fa",'w')

def reverse_complement(seq):
    seq_dict = {"A":"T", "G":"C", "T":"A", "C":"G"}
    complementary_seq = ""
    for i in seq:
        complementary_seq = complementary_seq + seq_dict[i]
    rev_comp_seq = complementary_seq[::-1]
    return rev_comp_seq
            
# with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-1stAmplicon_In1.fastq", 'r') as fastq_file:
with open("/home/TEM1_landscape_data/Nucleome_data/new_ccs_reads/Hifi-2ndAmplicon_In2.fastq", 'r') as fastq_file:
    content = fastq_file.readlines()
    fastq_file.close()
for i in range(0, len(content), 4):
    if (i+1) < len(content) and len(content[i+1])>980:   
        if re.search(r'^.AGGCAC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.GGCACC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.GCACCT', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.CACCTA', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.ACCTAT', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.CCTATC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.CTATCT', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.TATCTC', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.ATCTCA', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
                req_seq = content[i+1][917:].strip()
                req_rev_seq = reverse_complement(req_seq)
                outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
        elif re.search(r'^.TCTCAG', content[i + 1]):
            match = re.search(r"\B.AGGGGTT.....", content[i+1])
            if match:
              req_seq = content[i+1][917:].strip()
              req_rev_seq = reverse_complement(req_seq)
              outfile.write(">" + content[i].strip() + "\n" + req_rev_seq + "\n")
outfile.close()