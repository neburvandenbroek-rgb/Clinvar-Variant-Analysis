#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <sys/wait.h>

/*
Returns file size in bytes for given path.

Arguments:
- filename: path to the file
Returns:
- file size in bytes, or -1 if there was an error opening the file
*/
int get_file_size(const char *filename) {
    // function to get file size in bytes
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        perror("Error opening file");
        return -1;
    }
    fseek(file, 0, SEEK_END); // Move the file pointer to the end of the file
    long size = ftell(file); // Get the current position of the file pointer, which is the size of the file
    fclose(file);
    return size;
}

int split_file_into_chunks(int total_processes, const char *filename) {
    // function to split file into chunks based on total processes
    // this value we use to determine where should each process start and end reading the file
    long size = get_file_size(filename);
    if (size < 0) {
        return -1; // Error getting file size
    }
    long chunk_size = size / total_processes;
    if (chunk_size == 0) {
        chunk_size = 1;
    }
    return chunk_size;
}

void parse_info(const char *info, const char *search_key, char *result) {
    char buf[4096];
    strncpy(buf, info, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';

    size_t key_len = strlen(search_key);        // ← только один раз
    char *tok = strtok(buf, ";");
    while (tok) {
        if (strncmp(tok, search_key, key_len) == 0 && tok[key_len] == '=') {
            char *value = tok + key_len + 1;
            strncpy(result, value, 255);
            result[255] = '\0';
            return;
        }
        tok = strtok(NULL, ";");
    }
        result[0] = '\0'; // Если ключ не найден, возвращаем пустую строку    
}
void parse_line(const char *line, FILE *csv) {
    if (!line || line[0] == '#') return; // пропускаем заголовок

    char buf[4096]; 
    strncpy(buf, line, sizeof(buf) - 1); // копируем строку в буфер, чтобы не изменять оригинальную строку, которую мы получили от fgets
    buf[sizeof(buf) - 1] = '\0';

    char *cols[8] = {0}; // массив для хранения 8 столбцов, а почему через pointers? потому что мы будем использовать strtok, который возвращает указатели на части строки
    int i = 0;

    char *tok = strtok(buf, "\t"); // разбиваем строку на части по табуляции, strtok возвращает указатель на первую часть строки, а при последующих вызовах возвращает указатель на следующую часть строки, пока не достигнет конца строки
    while (tok && i < 8) {
        cols[i++] = tok;
        tok = strtok(NULL, "\t");
    }

    if (i < 8) return; // строка короче ожидаемого формата

    // #CHROM POS ID REF ALT QUAL FILTER INFO
    char *chrom  = cols[0];
    char *pos    = cols[1];
    char *id     = cols[2];
    char *ref    = cols[3];
    char *alt    = cols[4];
    char *qual   = cols[5];
    char *filter = cols[6];
    char *info   = cols[7];

    char clnsig[256];
    char clnvc[256];

    parse_info(info, "CLNSIG", clnsig); 
    parse_info(info, "CLNVC", clnvc);
    
    if (clnsig[0] == '\0' || clnvc[0] == '\0') return; // если один из ключей не найден, пропускаем эту строку
    fprintf(csv, "%s,%s,%s,%s,%s,%s,%s\n", chrom, pos,id, ref, alt, clnsig, clnvc);

    (void)id;
    (void)qual;
    (void)filter;
}


int process_chunk(int process_id, int total_processes, long chunk_size, const char *filename, FILE *csv) {
    // function to process a chunk of the file based on the process ID and chunk size
    long start = process_id * chunk_size;
    long end = (process_id + 1) * chunk_size;
    if (process_id == total_processes - 1) {
        end = get_file_size(filename); // Ensure the last process reads until the end of the file
    }


    // we need to read file from size of chunk, look if previous simbol is \n, if not we need to read until we find \n to ensure we are reading complete lines
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        perror("Error opening file");
        return -1;
    }
    fseek(file, start, SEEK_SET); // Move the file pointer to the start of the chunk
    if (start != 0) {
        // If not the first chunk, we need to ensure we start reading from the next line
        char c;
        while ((c = fgetc(file)) != EOF) {
            if (c == '\n') {
                break; // Found the end of the line, we can start reading from here
            }
        }
    }

    // Now we can read the chunk until we reach the end of the chunk or the end of the file
    char buffer[1024]; // Buffer to hold lines from the file
    int counter = 0; // Counter to keep track of how many lines we've read
    while (ftell(file) < end && fgets(buffer, sizeof(buffer), file) != NULL) {
        // Process the line in buffer
        counter++;
        parse_line(buffer, csv); // Call the parse_line function to process the line and write to CSV
    }
    fclose(file);
    printf("Process %d processed %d lines.\n", process_id, counter); // Print how many lines this process has processed
    return 0; // Placeholder return value
}

int merge_csv_parts(const char *output_csv, int total_processes) {
    FILE *out = fopen(output_csv, "w");
    if (out == NULL) {
        perror("Error opening final CSV file");
        return -1;
    }

    fprintf(out, "CHROM,POS,ID,REF,ALT,CLNSIG,CLNVC\n");

    char part_name[512];
    char buffer[4096];

    for (int i = 0; i < total_processes; i++) {
        snprintf(part_name, sizeof(part_name), "%s.part.%d", output_csv, i); // formats name
        FILE *part = fopen(part_name, "r");
        if (part == NULL) {
            perror("Error opening part file");
            fclose(out);
            return -1;
        }
        // Read each part file and write its contents to the final output CSV
        while (fgets(buffer, sizeof(buffer), part) != NULL) {
            fputs(buffer, out);
        }

        fclose(part);
        remove(part_name); // Remove the temporary part file after merging
    }

    fclose(out);
    return 0;
}


/*
C script that parsed clinvar.vcf file and writes to output.csv file with columns CHROM, POS, ID, REF, ALT, CLNSIG, CLNVC.
*/
int main(int argc, char *argv[]) {
    // Default values for input file, output file, and number of processes
    const char *filename = "clinvar.vcf";
    const char *output_csv = "output.csv";
    int total_processes = 4;
    // Check for --help or -h argument
    if (argc > 1 && (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0)) {
        printf("Usage: %s [input.vcf] [output.csv] [num_processes]\n", argv[0]);
        printf("Defaults: input.vcf=clinvar.vcf, output.csv=output.csv, num_processes=4\n");
        return 0;
    }

    // parse command line arguments for filename, output_csv, and total_processes
    if (argc >= 2) {
        filename = argv[1];
    }
    if (argc >= 3) {
        output_csv = argv[2];
    }
    if (argc >= 4) {
        total_processes = atoi(argv[3]);
        if (total_processes <= 0) {
            fprintf(stderr, "num_processes must be > 0\n");
            return -1;
        }
    }
    if (argc > 4) {
        fprintf(stderr, "Too many arguments. Use --help for usage.\n");
        return -1;
    }

    // print the input parameters for debugging purposes
    printf("Input file: %s\n", filename);
    printf("Output file: %s\n", output_csv);
    printf("Total processes: %d\n", total_processes);
    
    // Get the chunk size for each process
    long chunk_size = split_file_into_chunks(total_processes, filename);
    if (chunk_size <= 0) {
        fprintf(stderr, "Failed to compute chunk size. Check input file and num_processes.\n");
        return -1; // Error splitting file into chunks
    }

    // Allocate memory for process IDs
    pid_t *pids = malloc(sizeof(pid_t) * total_processes); //pid_t is a type that represents process IDs, we need an array of them to store the PIDs of the worker processes we will spawn
    if (pids == NULL) {
        fprintf(stderr, "Failed to allocate memory for process IDs.\n");
        return -1;
    }

    // Spawn worker processes
    for (int i = 0; i < total_processes; i++) {
        pid_t pid = fork();
        // check if fork was successful
        if (pid < 0) {
            perror("fork failed");
            free(pids);
            return -1;
        }
        // In the child process, we will process the assigned chunk of the file
        if (pid == 0) {
            char part_name[512];
            snprintf(part_name, sizeof(part_name), "%s.part.%d", output_csv, i); // snprintf is used to create a unique filename for each part of the CSV that each worker process will write to, based on the output_csv name and the process ID (i)

            FILE *part_csv = fopen(part_name, "w");
            if (part_csv == NULL) {
                perror("Error opening part CSV file");
                _exit(1);
            }

            int rc = process_chunk(i, total_processes, chunk_size, filename, part_csv);
            fclose(part_csv);
            _exit(rc == 0 ? 0 : 1);
        }

        pids[i] = pid;
    }

    // Wait for all workers
    for (int i = 0; i < total_processes; i++) {
        int status = 0;
        // waitpid is used to wait for each worker process to finish and check its exit status, if any worker process fails (returns a non-zero exit code), we print an error message and return -1 to indicate that there was an error processing the chunks
        if (waitpid(pids[i], &status, 0) < 0) {
            perror("waitpid failed");
            free(pids);
            return -1;
        }
        // Check if the worker process exited successfully
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            fprintf(stderr, "Worker %d failed\n", i);
            free(pids);
            return -1; // Error processing chunk
        }
    }
    // Free the allocated memory for process IDs(for leftover)
    free(pids);

    if (merge_csv_parts(output_csv, total_processes) < 0) {
        return -1;
    }

    return 0;
}