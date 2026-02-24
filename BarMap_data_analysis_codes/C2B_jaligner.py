import subprocess
import os
import sys
import time
import jalign_parsing_v2

start = int(sys.argv[1])
end = int(sys.argv[2])
job_id = int(sys.argv[3])
print("start: " + str(start))
print("end: " + str(end))
print("Job_ID: " + str(job_id))
wait = int(sys.argv[3])*15
print("Waiting for seconds: " + str(wait))
time.sleep(wait)
f = open("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_JAlignerInput.fa", 'r')
temp_out_folder = "/home/TEM1_landscape_data/anamika/test_align/"
aligned_out_folder = "/home/TEM1_landscape_data/anamika/aligned_BarMap4_promoter_data/"
output_tsv_folder = "/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_TSVs/"
try:
    os.mkdir(temp_out_folder)
except FileExistsError:
    pass
# try:
# os.mkdir(temp_out_folder + "ref/")
# except FileExistsError:
# pass
try:
    os.mkdir(temp_out_folder + "seq/")
except FileExistsError:
    pass
try:
    os.mkdir(aligned_out_folder)
except FileExistsError:
    pass
try:
    os.mkdir(output_tsv_folder)
except FileExistsError:
    pass
'''reads = []
for line in f:
    read = line.split('\t')[0]
    reads.append(read)
content = reads[start:end]'''
content = f.readlines()[start:end]
#print(content)
print("Processing sequences: " + str(len(content)))
# Creating reference file
ref_file_name = temp_out_folder + "ref/" + "BarMap1_barcode_ref.fa"  # content[0].split('>')[1].strip() + ".fa"
# ref_file = open(ref_file_name, "w")

# ref_file.write(content[0])
# ref_file.write(content[1])
# ref_file.close()
# Creating sequence file and processing
seq_file_name = temp_out_folder + "seq/seq_job_" + str(job_id) + ".fa"
aligned_file_name = aligned_out_folder + "aligned_" + str(job_id) + ".fa"
output_tsv_name = output_tsv_folder + "tsv_" + str(job_id) + ".tsv"
output_tsv = open(output_tsv_name, 'w')
qs = ''
print_header = True
for i in range(0, len(content), 3):
    seq_file = open(seq_file_name, "w")
    seq_file.write(content[i] + "\n")
    seq_file.write(content[i + 1])
    seq_file.close()
    qs = content[i + 2]
    # Creating aligned file
    #aligned_file_name = aligned_out_folder + "aligned_" + content[i].split('>')[1].strip() + ".fa"
    aligned_file = open(aligned_file_name, "w")
    print("########Sequence_number########: " + str(i/3))
    # Calling aligner for alignment
    subprocess.call(
        ['java', '-jar', '/home/TEM1_landscape_data/anamika/JAligner-1.0/jaligner.jar', ref_file_name, seq_file_name,
         'BLOSUM80', '10.0', '0.5'], stdout=aligned_file)
    aligned_file.close()
    jalign_parsing_v2.process(aligned_file_name, output_tsv, content[i], print_header, qs)
    print_header = False
os.remove(aligned_file_name)
os.remove(seq_file_name)
# os.remove(ref_file_name)
