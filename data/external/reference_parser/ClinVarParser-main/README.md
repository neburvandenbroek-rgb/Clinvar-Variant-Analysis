# Documentation
Point of this project, is to analyze trends that occur in classifications of variants, based mostly on parsing the database of `Clinvar`.

## Plan April 2026
To begin, we need to structure all possible data in one big table. All `.vcf` files are all around ~250-500 MB, so combined table would in worst case scenario consume ~700-1000 MB. 
So, we need to parse all `Clinvar` files and generate following table, where each row contains:

```
ID: <identical number>
<date point classification 1>: <value>
<date point classification 2>: <value>
...
<date point classification N>: <value>
```

At the end, we would get something like this, but way bigger and unreadable:

| ID  | 2025_w1 | 2025_w2 | 2025_w3 | 2025_w4 |
| --- | ------- | ------- | ------- | ------- |
| 101 | 1       | 1       | 1       | 1       |
| 102 | -1      | -1      | 2       | 3       |
| 103 | 1       | -1      | 2       | -1      |

Then, we can began to work with tools that can find some statistical trends or visualize this multidimensional data in attempt to find some patterns.

**Would perhaps be nice to check if there are papers about it. (TODO)**

To create this, following scripts:
```
ClinvarParser/
├── main.py # handles the whole pipeline
├── filter.script  
├── collector.script  
├── vcf_url.txt # list of vcf-url's
├── vcf_files/
│	└── <files.vcf.gz>
├── filtered/
│	└── <filter_file.csv>
└── tmp/ # temporary folder for scripts use cases
	└── <copy_filter_file.csv>
```

- `main.py` - main script that runs the whole pipeline, reads the urls(for now) from `vcf_url.txt`, downloads, unzips, runs .scripts and clears the left over files if they are present .
- `filter.script` - c-script that parsers needed data out of .vcf files and saves in more comfortable to work with .csv file, in `filtered/` directory; (more about in [documentation](docs/filter.md)).
- `collector.script` - c-script that makes a copy of files from `filtered/`,  into `tmp/`, and  process it so into one big csv files, with ID-record for variant, and his classification in AMGC/AMP in numerical format. (where 0 is `BENIGN` and 4 is `PATHOGENIC`)(more about in [documentation](docs/collecter.md)).
