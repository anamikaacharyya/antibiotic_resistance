from subprocess import Popen, PIPE
import time
import math

f = open("/home/TEM1_landscape_data/anamika/BarMap_data/BarMap4_data/BarMap4_promoter_JAlignerInput.fa", 'r')
lines = len(f.readlines())
block_size = 207945.0
num_process = math.ceil(lines / block_size)

running_procs = []
start = 0
for i in range(num_process):
    end = int((i + 1) * block_size)
    process = Popen(
        ['python3', '/home/TEM1_landscape_data/anamika/final_python_codes/jaligner.py', str(start), str(end), str(i)])
    # process = Popen(['python3', '/home/TEM1_landscape_data/anamika/test.py', str(start), str(end)])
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
