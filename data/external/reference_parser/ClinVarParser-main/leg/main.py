# simple request script that can download file from Clinvar site the VCF.xml.gz file and save it to the current directory
import shutil

import requests

import gzip

url = ["https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/clinvar_20181217.vcf.gz","https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/clinvar_20181225.vcf.gz"]
for u in url:
    response = requests.get(u)
    if response.status_code == 200:
        print(f"File download started for {u}.")
        filename = u.split("/")[-1]
        with open(filename, "wb") as f:
            f.write(response.content)
        print(f"File {filename} downloaded successfully.")
        if filename.endswith(".gz"):
            with gzip.open(filename, "rb") as f_in:
                with open(filename[:-3], "wb") as f_out:
                    shutil.copyfileobj(f_in, f_out)
            print(f"File {filename} unzipped successfully.")
    else:
        print(f"Failed to download file {u}. Status code: {response.status_code}")

# we run script "./filter [filename] [output_filename]" to filter the VCF file and save the output to the current directory
import subprocess
import os
for u in url:
    filename = u.split("/")[-1]
    output_filename = filename[:-3] + "_filtered.csv"
    command = f"./filter {filename[:-3]} {output_filename}"
    subprocess.run(command, shell=True)
    print(f"File {filename[:-3]} filtered successfully and saved as {output_filename}.")
# then we need to put filtered files in a folder named "filtered_files"
if not os.path.exists("filtered_files"):
    os.makedirs("filtered_files")
for u in url:
    filename = u.split("/")[-1]
    output_filename = filename[:-3] + "_filtered.csv"
    shutil.move(output_filename, os.path.join("filtered_files", output_filename))
    print(f"File {output_filename} moved to filtered_files folder successfully.")

# and then we run script csv_merger to merge the filtered files into a single csv file named "merged.csv"
# we run script "./csv_merger [input_folder] [output_file]" to merge the filtered files into a single csv file named "merged.csv"
command = f"./csv_merger filtered_files merged.csv"
subprocess.run(command, shell=True)
print(f"Filtered files merged successfully and saved as merged.csv.")

