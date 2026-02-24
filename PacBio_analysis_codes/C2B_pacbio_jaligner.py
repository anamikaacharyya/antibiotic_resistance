import subprocess
import os
import sys
import time
###### keep pacbio_jaligner_parsing.py in the same folder as pacbio_runner.py, pacbio_jaligner.py ######
import pacbio_jaligner_parsing

start = int(sys.argv[1])
end = int(sys.argv[2])
job_id = int(sys.argv[3])
print("start: " + str(start))
print("end: " + str(end))
print("Job_ID: " + str(job_id))
wait = int(sys.argv[3])*15
print("Waiting for seconds: " + str(wait))
time.sleep(wait)

###### Give the path of processed input Fastq file you want to analyze ######
f = open("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_input/forward_barcode_In1.fa", 'r')

###### Give the path of folder where you want to create reference file ######
temp_out_folder = "/home/anamika/TEM1_project/test_align/"

####### Give the path of folder where you want the aligned reads to be temporarily saved and after reading from there you will delete them to free up disk space #######
aligned_out_folder = "/home/anamika/TEM1_project/aligned_pacbio_data/"

###### Give the path of folder where you want to save your TSVs containing insertions, deletions and mutations information and later merge them (or not) as required given the coverage of your reads #######
output_tsv_folder = "/home/anamika/TEM1_project/Nucleome_analyses/JAligner_output/"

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
print("Processing sequences: " + str(len(content)/2))
############ Creating reference file ###################
ref_file_name = temp_out_folder + "ref/" + "nucleome_barcode_ref.fa"  # content[0].split('>')[1].strip() + ".fa"
# ref_file = open(ref_file_name, "w")

# ref_file.write(content[0])
# ref_file.write(content[1])
# ref_file.close()

################## Creating sequence file and processing ##################
seq_file_name = temp_out_folder + "seq/seq_job_" + str(job_id) + ".fa"
aligned_file_name = aligned_out_folder + "aligned_" + str(job_id) + ".fa"
output_tsv_name = output_tsv_folder + "nucleome_barcode_In1" + ".tsv"
output_tsv = open(output_tsv_name, 'w')

print_header = True
for i in range(0, len(content), 2):
    seq_file = open(seq_file_name, "w")
    seq_file.write(content[i] + "\n")
    seq_file.write(content[i + 1])
    seq_file.close()
 
    # Creating aligned file
    #aligned_file_name = aligned_out_folder + "aligned_" + content[i].split('>')[1].strip() + ".fa"
    aligned_file = open(aligned_file_name, "w")
    print("########Sequence_number########: " + str((i/2)+1))
    ################## Calling aligner for alignment #################
    ####### third argument is the path of .jar file of JAligner #########
    subprocess.call(
        ['java', '-jar', '/home/TEM1_landscape_data/anamika/JAligner-1.0/jaligner.jar', ref_file_name, seq_file_name,
         'BLOSUM80', '40.0', '0.5'], stdout=aligned_file)
    aligned_file.close()
    ####### Calling pacbio_jaligner_parsing.py #######
    pacbio_jaligner_parsing.process(aligned_file_name, output_tsv, content[i], print_header)
    print_header = False
os.remove(aligned_file_name)
os.remove(seq_file_name)
# os.remove(ref_file_name)