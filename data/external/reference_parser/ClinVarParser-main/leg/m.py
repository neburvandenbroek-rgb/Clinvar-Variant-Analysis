import csv

# we need to open output file and check every line
with open("output.csv", "r") as f:
    reader = csv.reader(f)
    vus1 = 0 
    vus2 = 0
    for i, row in enumerate(reader):
        # if the line contains "Pathogenic" in the 5th column, we need to print the line
        if row[1].isdigit() and int(row[1]) == 2:
          vus1 += 1
        if row[2].isdigit() and int(row[2]) == 2:
          vus2 += 1
    print (f"Number of VUS1: {vus1}")
    print (f"Number of VUS2: {vus2}")
    print (f"Number of lines: {i+1}")
