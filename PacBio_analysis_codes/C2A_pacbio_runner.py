from subprocess import Popen, PIPE

import time
import math

## Give the path of processed input Fastq file you want to analyze ##
f = open("/home/anamika/TEM1_project/Nucleome_analyses/JAligner_input/forward_barcode_In1.fa", 'r')
lines = len(f.readlines())
block_size = 207945.0
num_process = math.ceil(lines / block_size)

running_procs = []
start = 0
for i in range(num_process):
    end = int((i + 1) * block_size)
    ##### second argument is the path of .py file to run JAligner #####
    process = Popen(
        ['python3', '/home/anamika/TEM1_project/pacbio_jaligner.py', str(start), str(end), str(i)])
    start = end
    running_procs.append(process)

count = 0
while running_procs:
    for proc in running_procs:
        retcode = proc.poll()
        if retcode is not None:  # Process finished.
            running_procs.remove(proc)
            count += 1
            print("Process finished  " + str(count))
            break
        else:  # No process is done, wait a bit and check again.
            time.sleep(.1)
            continue

print("Finished!!")