import sys
import os
import subprocess

input_directory = sys.argv[1]
output_directory = sys.argv[2]

files = []

for file in os.listdir(input_directory):
    if file.endswith(".mps"):
        files.append(file)

print(f"{len(files)} files total.")

for file in files:
    print(f"processing {os.path.join(input_directory, file)} ...")
    subprocess.run(["./main.out", f"{1e-6}", f"{"detect-cycling"}", f"{os.path.join(input_directory, file)}", f"{os.path.join(output_directory, file).replace(".mps", ".txt")}"])
