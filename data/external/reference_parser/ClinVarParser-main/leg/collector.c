#include <stdio.h>
#include <string.h>
#include <stdlib.h>

typedef enum {
    CLNSIG_BENIGN            = 0,
    CLNSIG_LIKELY_BENIGN     = 1,
    CLNSIG_VUS               = 2,
    CLNSIG_LIKELY_PATHOGENIC = 3,
    CLNSIG_PATHOGENIC        = 4,
    CLNSIG_UNKNOWN           = -1
} ClnSig;

ClnSig parse_clnsig(const char *s) {
    if (strstr(s, "Likely_pathogenic"))            return CLNSIG_LIKELY_PATHOGENIC;
    if (strstr(s, "Pathogenic"))                   return CLNSIG_PATHOGENIC;
    if (strstr(s, "Likely_benign"))                return CLNSIG_LIKELY_BENIGN;
    if (strstr(s, "Benign"))                       return CLNSIG_BENIGN;
    if (strstr(s, "Uncertain_significance"))       return CLNSIG_VUS;
    return CLNSIG_UNKNOWN;
}


typedef struct {
    int chrom, pos, id, ref, alt, clnsig;  // индексы колонок
} ColIdx;

// Разбивает строку по запятым, возвращает массив указателей
int split_csv(char *line, char *fields[], int max) {
    int n = 0;
    char *p = line;
    while (n < max) {
        fields[n++] = p;
        p = strchr(p, ','); // ищем запятую в строке
        if (!p) break;
        *p++ = 0; // заменяем запятую на нулевой символ и двигаем указатель дальше
    }
    return n;
}

ColIdx parse_header(char *line) {
    // Ищем индексы нужных колонок
    char *fields[64]; 
    int n = split_csv(line, fields, 64);
    ColIdx idx = {-1,-1,-1,-1,-1,-1}; 
    for (int i = 0; i < n; i++) {
        if (!strcmp(fields[i], "CHROM"))  idx.chrom  = i; 
        if (!strcmp(fields[i], "POS"))    idx.pos    = i;
        if (!strcmp(fields[i], "ID"))     idx.id     = i;
        if (!strcmp(fields[i], "REF"))    idx.ref    = i;
        if (!strcmp(fields[i], "ALT"))    idx.alt    = i;
        if (!strcmp(fields[i], "CLNSIG")) idx.clnsig = i;
    }
    return idx;
}

typedef struct Record {
    char key[128];       // "1:66926:AG:A"
    char date[32];       // имя файла / дата
    int  clnsig;         // 0..4 или -1
    struct Record *next;
} Record;

#define HASH_SIZE 4096

Record *table[HASH_SIZE];

// unsigned int hash_key(const char *k) {
//     unsigned int h = 5381;
//     while (*k) h = h * 33 ^ (unsigned char)*k++;
//     return h % HASH_SIZE;
// }

// void insert(const char *key, const char *date, int clnsig) {
//     unsigned int idx = hash_key(key);
//     Record *r = table[idx];
//     while (r) {
//         if (!strcmp(r->key, key) && !strcmp(r->date, date)) {
//             r->clnsig = clnsig; return;
//         }
//         r = r->next;
//     }
//     Record *nr = calloc(1, sizeof(Record));
//     strncpy(nr->key,  key,  sizeof(nr->key)-1);
//     strncpy(nr->date, date, sizeof(nr->date)-1);
//     nr->clnsig = clnsig;
//     nr->next = table[idx];
//     table[idx] = nr;
// }

// int lookup(const char *key, const char *date) {
//     unsigned int idx = hash_key(key);
//     Record *r = table[idx];
//     while (r) {
//         if (!strcmp(r->key, key) && !strcmp(r->date, date))
//             return r->clnsig;
//         r = r->next;
//     }
//     return -2;  // нет записи → заглушка
// }

// // Глобальные уникальные ключи и даты
// char all_keys[65536][128]; int nkeys  = 0;
// char all_dates[256][64];   int ndates = 0;

// void add_unique_key(const char *k) {
//     for (int i = 0; i < nkeys; i++) if (!strcmp(all_keys[i], k)) return;
//     strncpy(all_keys[nkeys++], k, 127);
// }
// void add_unique_date(const char *d) {
//     for (int i = 0; i < ndates; i++) if (!strcmp(all_dates[i], d)) return;
//     strncpy(all_dates[ndates++], d, 63);
// }

// void process_file(const char *filepath, const char *label) {
//     FILE *f = fopen(filepath, "r");
//     if (!f) { perror(filepath); return; }

//     char line[1024];
//     ColIdx col = {-1,-1,-1,-1,-1,-1};
//     int header_done = 0;

//     add_unique_date(label);

//     while (fgets(line, sizeof(line), f)) {
//         line[strcspn(line, "\r\n")] = 0;
//         if (!header_done) {
//             col = parse_header(line);
//             header_done = 1;
//             continue;
//         }
//         if (col.chrom < 0 || col.clnsig < 0) continue;

//         char *fields[64];
//         int n = split_csv(line, fields, 64);

//         if (col.clnsig >= n) continue;

//         // Строим ключ
//         char key[128];
//         snprintf(key, sizeof(key), "%s:%s:%s:%s",
//             col.chrom < n ? fields[col.chrom] : "?",
//             col.pos   < n ? fields[col.pos]   : "?",
//             col.ref   < n ? fields[col.ref]   : "?",
//             col.alt   < n ? fields[col.alt]   : "?");

//         int sig = parse_clnsig(fields[col.clnsig]);
//         insert(key, label, sig);
//         add_unique_key(key);
//     }
//     fclose(f);
// }

// #include <dirent.h>

// void process_dir(const char *dirpath) {
//     DIR *d = opendir(dirpath);
//     if (!d) { perror(dirpath); return; }
//     struct dirent *e;
//     while ((e = readdir(d))) {
//         // берём только .csv
//         char *ext = strrchr(e->d_name, '.');
//         if (!ext || strcmp(ext, ".csv")) continue;

//         char path[512];
//         snprintf(path, sizeof(path), "%s/%s", dirpath, e->d_name);
//         process_file(path, e->d_name);  // имя файла как "дата"
//     }
//     closedir(d);
// }

// void write_output(const char *outfile) {
//     FILE *f = fopen(outfile, "w");

//     fprintf(f, "key");
//     for (int d = 0; d < ndates; d++) fprintf(f, ",%s", all_dates[d]);
//     fprintf(f, "\n");

//     for (int k = 0; k < nkeys; k++) {
//         fprintf(f, "%s", all_keys[k]);
//         for (int d = 0; d < ndates; d++) {
//             int v = lookup(all_keys[k], all_dates[d]);
//             if (v == -2) fprintf(f, ",.");      // нет данных
//             else if (v == -1) fprintf(f, ",?"); // unknown clnsig
//             else fprintf(f, ",%d", v);
//         }
//         fprintf(f, "\n");
//     }
//     fclose(f);
// }

// int main(int argc, char *argv[]) {
//     if (argc < 3) {
//         fprintf(stderr, "Usage:\n");
//         fprintf(stderr, "  %s out.csv -d <dir>\n", argv[0]);
//         fprintf(stderr, "  %s out.csv file1.csv file2.csv ...\n", argv[0]);
//         return 1;
//     }

//     if (!strcmp(argv[2], "-d") && argc == 4) {
//         process_dir(argv[3]);
//     } else {
//         for (int i = 2; i < argc; i++)
//             process_file(argv[i], argv[i]);
//     }

//     write_output(argv[1]);
//     printf("Done: %d variants x %d files\n", nkeys, ndates);
//     return 0;
// }