#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <dirent.h>
#include <sys/stat.h>
#include <unistd.h>

#include "clnsig.h"
#include "bitmap.h"
#include "hashtable.h"
#include "filestate.h"
#include "worker.h"
#include "output.h"

/* ------------------------------------------------------------------ */
/* Утилиты                                                              */
/* ------------------------------------------------------------------ */

static int ends_with_csv(const char *s) {
    size_t n = strlen(s);
    return n > 4 && strcmp(s + n - 4, ".csv") == 0;
}

static int collect_from_dir(const char *dir, char ***out_paths, int *out_n) {
    DIR *d = opendir(dir);
    if (!d) { perror("opendir"); return -1; }

    int cap = 64, n = 0;
    char **paths = (char **)malloc((size_t)cap * sizeof(char *));

    struct dirent *ent;
    while ((ent = readdir(d)) != NULL) {
        if (!ends_with_csv(ent->d_name)) continue;
        size_t len = strlen(dir) + strlen(ent->d_name) + 2;
        char *p = (char *)malloc(len);
        snprintf(p, len, "%s/%s", dir, ent->d_name);
        if (n >= cap) { cap *= 2; paths = (char **)realloc(paths, (size_t)cap * sizeof(char *)); }
        paths[n++] = p;
    }
    closedir(d);

    *out_paths = paths;
    *out_n     = n;
    return 0;
}

static void make_tmp_dir(const char *path) {
    struct stat st;
    if (stat(path, &st) != 0)
        mkdir(path, 0755);
}

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: %s [OPTIONS] [file1.csv file2.csv ...]\n"
        "       %s [OPTIONS] --dir <directory>\n"
        "\n"
        "Options:\n"
        "  --threads N     Number of threads per file (default: 4)\n"
        "  --batch N       Max unique IDs per batch (default: 100000)\n"
        "  --dir DIR       Read all CSV files from directory\n"
        "  --out FILE      Output CSV file (default: output.csv)\n"
        "  --tmp DIR       Temp directory for copies and batches (default: .csv_tmp)\n"
        "  -h, --help      Show this help\n",
        prog, prog);
}

/* ------------------------------------------------------------------ */
/* main                                                                 */
/* ------------------------------------------------------------------ */

int main(int argc, char *argv[]) {
    int    n_threads = 4;
    size_t batch     = 100000;
    const char *out_file = "output.csv";
    const char *tmp_dir  = ".csv_tmp";
    const char *dir_arg  = NULL;

    char **input_files = NULL;
    int    n_files     = 0;

    /* --- Парсинг аргументов --- */
    int i = 1;
    while (i < argc) {
        if (strcmp(argv[i], "--threads") == 0 && i+1 < argc) {
            n_threads = atoi(argv[++i]);
            if (n_threads < 1) n_threads = 1;
        } else if (strcmp(argv[i], "--batch") == 0 && i+1 < argc) {
            batch = (size_t)atol(argv[++i]);
            if (batch < 1) batch = 1;
        } else if (strcmp(argv[i], "--out") == 0 && i+1 < argc) {
            out_file = argv[++i];
        } else if (strcmp(argv[i], "--tmp") == 0 && i+1 < argc) {
            tmp_dir = argv[++i];
        } else if (strcmp(argv[i], "--dir") == 0 && i+1 < argc) {
            dir_arg = argv[++i];
        } else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            usage(argv[0]);
            return 0;
        } else if (argv[i][0] != '-') {
            /* Явные файлы */
            input_files = (char **)realloc(input_files, (size_t)(n_files+1) * sizeof(char *));
            input_files[n_files++] = argv[i];
        } else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            usage(argv[0]);
            return 1;
        }
        i++;
    }

    /* --- Сбор файлов из директории --- */
    char **dir_files = NULL;
    int    n_dir     = 0;
    if (dir_arg) {
        if (collect_from_dir(dir_arg, &dir_files, &n_dir) != 0) return 1;
        /* Объединяем с явными */
        input_files = (char **)realloc(input_files, (size_t)(n_files + n_dir) * sizeof(char *));
        for (int j = 0; j < n_dir; j++)
            input_files[n_files++] = dir_files[j];
    }

    if (n_files == 0) {
        fprintf(stderr, "Error: no input CSV files specified.\n");
        usage(argv[0]);
        return 1;
    }

    printf("Files: %d | Threads: %d | Batch: %zu | Output: %s\n",
           n_files, n_threads, batch, out_file);

    /* --- Подготовка --- */
    make_tmp_dir(tmp_dir);

    /* Создаём FileState для каждого файла (копии + bitmap) */
    FileState **fstates = (FileState **)malloc((size_t)n_files * sizeof(FileState *));
    for (int fi = 0; fi < n_files; fi++) {
        fstates[fi] = filestate_create(input_files[fi], fi, tmp_dir);
        if (!fstates[fi]) {
            fprintf(stderr, "Failed to prepare file: %s\n", input_files[fi]);
            return 1;
        }
        printf("  [%d] %s — %zu data lines\n", fi, input_files[fi],
               fstates[fi]->n_data_lines);
    }

    /* Имена файлов для заголовка CSV (только basename) */
    const char **file_names = (const char **)malloc((size_t)n_files * sizeof(char *));
    for (int fi = 0; fi < n_files; fi++) {
        const char *b = strrchr(input_files[fi], '/');
        file_names[fi] = b ? b + 1 : input_files[fi];
    }

    /* --- Хэш-таблица --- */
    HashTable *ht = ht_create(batch, n_files);
    if (!ht) { fprintf(stderr, "Failed to create hash table\n"); return 1; }

    /* --- Батч-цикл --- */
    int   batch_num   = 0;
    int   cap_batches = 64;
    char **batch_paths = (char **)malloc((size_t)cap_batches * sizeof(char *));

    int all_done = 0;
    while (!all_done) {
        printf("\n=== Batch %d ===\n", batch_num);
        ht_reset(ht);

        /* Читаем файлы по очереди, каждый — многопоточно */
        for (int fi = 0; fi < n_files; fi++) {
            if (filestate_is_done(fstates[fi])) {
                printf("  [%d] done, skipping\n", fi);
                continue;
            }
            size_t skipped = process_file(fstates[fi], ht, n_threads);
            printf("  [%d] %s — table_full_skips: %zu | ht.count: %zu\n",
                   fi, file_names[fi], skipped, ht->count);
        }

        /* Если ничего не собрали — всё обработано */
        if (ht->count == 0) {
            printf("  Nothing collected, done.\n");
            break;
        }

        /* Сброс батча в промежуточный CSV */
        if (batch_num >= cap_batches) {
            cap_batches *= 2;
            batch_paths = (char **)realloc(batch_paths,
                                           (size_t)cap_batches * sizeof(char *));
        }
        size_t bpath_len = strlen(tmp_dir) + 32;
        batch_paths[batch_num] = (char *)malloc(bpath_len);
        snprintf(batch_paths[batch_num], bpath_len, "%s/batch_%04d.csv", tmp_dir, batch_num);

        if (flush_batch(ht, file_names, n_files, batch_paths[batch_num]) != 0) {
            fprintf(stderr, "Failed to write batch %d\n", batch_num);
            return 1;
        }
        printf("  Flushed %zu records → %s\n", ht->count, batch_paths[batch_num]);
        batch_num++;

        /* Проверяем — все ли файлы готовы */
        all_done = 1;
        for (int fi = 0; fi < n_files; fi++)
            if (!filestate_is_done(fstates[fi])) { all_done = 0; break; }
    }

    /* --- Финальный мёрж --- */
    printf("\nMerging %d batches → %s\n", batch_num, out_file);
    if (merge_batches((const char **)batch_paths, batch_num, out_file) != 0) {
        fprintf(stderr, "Failed to merge batches\n");
        return 1;
    }

    /* --- Очистка временных файлов --- */
    for (int b = 0; b < batch_num; b++) {
        remove(batch_paths[b]);
        free(batch_paths[b]);
    }
    free(batch_paths);

    for (int fi = 0; fi < n_files; fi++) {
        remove(fstates[fi]->copy_path);
        filestate_free(fstates[fi]);
    }
    free(fstates);

    ht_free(ht);
    free(file_names);
    if (dir_files) {
        for (int j = 0; j < n_dir; j++) free(dir_files[j]);
        free(dir_files);
    }
    free(input_files);

    printf("Done. Output: %s\n", out_file);
    return 0;
}
