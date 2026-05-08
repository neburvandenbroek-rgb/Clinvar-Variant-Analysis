import shutil
import requests
import gzip
import subprocess
import os
import csv

if __name__ == "__main__":
    # check if filtered_files folder exists, if not create it
    if not os.path.exists("filtered_files"):
        os.makedirs("filtered_files")
    with open("vcf_url.txt", "r") as f:
        url = [line.strip() for line in f.readlines()]
    for u in url:
        response = requests.get(u)
        if response.status_code == 200:
            print(f"File download started for {u}.")
            filename = u.split("/")[-1]
            with open(filename, "wb") as f:
                f.write(response.content)
            print(f"File {filename} downloaded successfully.")
            # unzip and use filter script to filter the VCF file and save the output to the filtered_files folder 
            # then delete the unzipped VCF file
            if filename.endswith(".gz"):
                with gzip.open(filename, "rb") as f_in:
                    with open(filename[:-3], "wb") as f_out:
                        shutil.copyfileobj(f_in, f_out)
                print(f"File {filename} unzipped successfully.")
            subprocess.run(f"./filter {filename[:-3]} filtered_files/{filename[:-3]}_filtered.csv", shell=True)
            print(f"File {filename[:-3]} filtered successfully and saved as filtered_files/{filename[:-3]}_filtered.csv.")
            os.remove(filename[:-3])
        else:
            print(f"Failed to download file {u}. Status code: {response.status_code}")
    # then we run script csv_merger to merge the filtered files into a single csv file named "merged.csv"
    subprocess.run(f"./csv_merger filtered_files merged.csv", shell=True)
    print(f"Filtered files merged successfully and saved as merged.csv.")
    # and at the end we need to remove temporary tmp folder and all files in it
    shutil.rmtree(".csv_tmp")
    print(f"Temporary folder .csv_tmp and all files in it removed successfully.")