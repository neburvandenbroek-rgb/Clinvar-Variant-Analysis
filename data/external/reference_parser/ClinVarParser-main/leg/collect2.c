/*
 * merge_vcf.c — многопоточный мёрджер CSV с CLNSIG
 *
 * Компиляция:
 *   gcc -O2 -Wall -o merge_vcf merge_vcf.c -lpthread
 *
 * Использование:
 *   ./merge_vcf out.csv -d <dir>
 *   ./merge_vcf out.csv file1.csv file2.csv ...
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <dirent.h>

/* ─────────────────────────────────────────────
   Константы
───────────────────────────────────────────── */
#define MAX_FILES     512
#define MAX_KEYS      65536
#define MAX_DATES     512
#define HASH_SIZE     8192
#define MAX_FIELDS    64
#define KEY_LEN       128
#define LABEL_LEN     256
#define LINE_LEN      2048
#define POOL_SIZE     8      /* кол-во потоков в пуле */

/* ─────────────────────────────────────────────
   CLNSIG: маппинг строки → число
───────────────────────────────────────────── */
typedef enum {
    SIG_BENIGN            = 0,
    SIG_LIKELY_BENIGN     = 1,
    SIG_VUS               = 2,
    SIG_LIKELY_PATHOGENIC = 3,
    SIG_PATHOGENIC        = 4,
    SIG_UNKNOWN           = -1
} ClnSig;

static ClnSig parse_clnsig(const char *s) {
    /* порядок важен: сначала составные */
    if (strstr(s, "Pathogenic/Likely_pathogenic")) return SIG_LIKELY_PATHOGENIC;
    if (strstr(s, "Likely_pathogenic"))            return SIG_LIKELY_PATHOGENIC;
    if (strstr(s, "Pathogenic"))                   return SIG_PATHOGENIC;
    if (strstr(s, "Likely_benign"))                return SIG_LIKELY_BENIGN;
    if (strstr(s, "Benign/Likely_benign"))         return SIG_LIKELY_BENIGN;
    if (strstr(s, "Benign"))                       return SIG_BENIGN;
    if (strstr(s, "Uncertain_significance"))       return SIG_VUS;
    return SIG_UNKNOWN;
}

/* ─────────────────────────────────────────────
   Хэш-таблица: (key, date) → clnsig
───────────────────────────────────────────── */
typedef struct HEntry {
    char key[KEY_LEN];
    char date[LABEL_LEN];
    int  clnsig;
    struct HEntry *next;
} HEntry;

typedef struct {
    HEntry        **buckets;
    pthread_mutex_t lock;
} HashMap;

static HashMap g_map;

static unsigned int hash_kd(const char *k, const char *d) {
    unsigned int h = 5381;
    while (*k) h = h * 33 ^ (unsigned char)*k++;
    while (*d) h = h * 33 ^ (unsigned char)*d++;
    return h % HASH_SIZE;
}

static void map_set(HashMap *m, const char *key, const char *date, int clnsig) {
    unsigned int idx = hash_kd(key, date);
    pthread_mutex_lock(&m->lock);
    HEntry *e = m->buckets[idx];
    while (e) {
        if (!strcmp(e->key, key) && !strcmp(e->date, date)) {
            e->clnsig = clnsig;
            pthread_mutex_unlock(&m->lock);
            return;
        }
        e = e->next;
    }
    HEntry *ne = calloc(1, sizeof(HEntry));
    strncpy(ne->key,  key,  KEY_LEN - 1);
    strncpy(ne->date, date, LABEL_LEN - 1);
    ne->clnsig  = clnsig;
    ne->next    = m->buckets[idx];
    m->buckets[idx] = ne;
    pthread_mutex_unlock(&m->lock);
}

/* -2 = нет записи */
static int map_get(HashMap *m, const char *key, const char *date) {
    unsigned int idx = hash_kd(key, date);
    HEntry *e = m->buckets[idx];
    while (e) {
        if (!strcmp(e->key, key) && !strcmp(e->date, date))
            return e->clnsig;
        e = e->next;
    }
    return -2;
}

/* ─────────────────────────────────────────────
   Глобальные списки уникальных ключей и дат
───────────────────────────────────────────── */
static char g_keys [MAX_KEYS ][KEY_LEN  ];  static int g_nkeys  = 0;
static char g_dates[MAX_DATES][LABEL_LEN];  static int g_ndates = 0;
static pthread_mutex_t g_keys_lock  = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t g_dates_lock = PTHREAD_MUTEX_INITIALIZER;

static void add_key(const char *k) {
    pthread_mutex_lock(&g_keys_lock);
    for (int i = 0; i < g_nkeys; i++)
        if (!strcmp(g_keys[i], k)) { pthread_mutex_unlock(&g_keys_lock); return; }
    if (g_nkeys < MAX_KEYS)
        strncpy(g_keys[g_nkeys++], k, KEY_LEN - 1);
    pthread_mutex_unlock(&g_keys_lock);
}

static void add_date(const char *d) {
    pthread_mutex_lock(&g_dates_lock);
    for (int i = 0; i < g_ndates; i++)
        if (!strcmp(g_dates[i], d)) { pthread_mutex_unlock(&g_dates_lock); return; }
    if (g_ndates < MAX_DATES)
        strncpy(g_dates[g_ndates++], d, LABEL_LEN - 1);
    pthread_mutex_unlock(&g_dates_lock);
}

/* ─────────────────────────────────────────────
   Парсинг CSV
───────────────────────────────────────────── */
typedef struct { int chrom, pos, ref, alt, clnsig; } ColIdx;

static int split_csv(char *line, char *f[], int max) {
    int n = 0;
    char *p = line;
    while (n < max) {
        f[n++] = p;
        p = strchr(p, ',');
        if (!p) break;
        *p++ = 0;
    }
    return n;
}

static ColIdx parse_header(char *line) {
    ColIdx c = {-1,-1,-1,-1,-1};
    char *f[MAX_FIELDS];
    int n = split_csv(line, f, MAX_FIELDS);
    for (int i = 0; i < n; i++) {
        if (!strcmp(f[i], "CHROM"))  c.chrom  = i;
        if (!strcmp(f[i], "POS"))    c.pos    = i;
        if (!strcmp(f[i], "REF"))    c.ref    = i;
        if (!strcmp(f[i], "ALT"))    c.alt    = i;
        if (!strcmp(f[i], "CLNSIG")) c.clnsig = i;
    }
    return c;
}

/* ─────────────────────────────────────────────
   Обработка одного файла (запускается в потоке)
───────────────────────────────────────────── */
typedef struct {
    char filepath[512];
    char label[LABEL_LEN];
} FileTask;

static void process_file(const FileTask *task) {
    FILE *fp = fopen(task->filepath, "r");
    if (!fp) { perror(task->filepath); return; }

    add_date(task->label);

    char line[LINE_LEN];
    ColIdx col = {-1,-1,-1,-1,-1};
    int header_done = 0;

    while (fgets(line, sizeof(line), fp)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!*line) continue;

        if (!header_done) {
            col = parse_header(line);
            header_done = 1;
            if (col.clnsig < 0)
                fprintf(stderr, "WARN: no CLNSIG column in %s\n", task->filepath);
            continue;
        }
        if (col.clnsig < 0) continue;

        char tmp[LINE_LEN];
        strncpy(tmp, line, LINE_LEN - 1);

        char *f[MAX_FIELDS];
        int n = split_csv(tmp, f, MAX_FIELDS);
        if (col.clnsig >= n) continue;

        char key[KEY_LEN];
        snprintf(key, sizeof(key), "%s:%s:%s:%s",
            (col.chrom < n) ? f[col.chrom] : "?",
            (col.pos   < n) ? f[col.pos]   : "?",
            (col.ref   < n) ? f[col.ref]   : "?",
            (col.alt   < n) ? f[col.alt]   : "?");

        int sig = parse_clnsig(f[col.clnsig]);
        map_set(&g_map, key, task->label, sig);
        add_key(key);
    }
    fclose(fp);
}

/* ─────────────────────────────────────────────
   Пул потоков
───────────────────────────────────────────── */
typedef struct {
    FileTask   *queue;          /* массив задач             */
    int         queue_size;     /* всего задач              */
    int         next;           /* следующая задача         */
    pthread_mutex_t lock;
    pthread_cond_t  cond;
    int         done;           /* флаг завершения          */
} ThreadPool;

static void *worker(void *arg) {
    ThreadPool *pool = arg;
    while (1) {
        pthread_mutex_lock(&pool->lock);
        while (pool->next >= pool->queue_size && !pool->done)
            pthread_cond_wait(&pool->cond, &pool->lock);

        if (pool->next >= pool->queue_size) {
            pthread_mutex_unlock(&pool->lock);
            return NULL;
        }
        int idx = pool->next++;
        pthread_mutex_unlock(&pool->lock);

        process_file(&pool->queue[idx]);
        printf("  [done] %s\n", pool->queue[idx].label);
    }
}

static void run_pool(FileTask *tasks, int ntasks) {
    ThreadPool pool = {
        .queue      = tasks,
        .queue_size = ntasks,
        .next       = 0,
        .done       = 0
    };
    pthread_mutex_init(&pool.lock, NULL);
    pthread_cond_init(&pool.cond, NULL);

    int nthreads = (ntasks < POOL_SIZE) ? ntasks : POOL_SIZE;
    pthread_t threads[POOL_SIZE];

    for (int i = 0; i < nthreads; i++)
        pthread_create(&threads[i], NULL, worker, &pool);

    /* будим потоки, которые могли уснуть сразу */
    pthread_mutex_lock(&pool.lock);
    pool.done = 1;
    pthread_cond_broadcast(&pool.cond);
    pthread_mutex_unlock(&pool.lock);

    for (int i = 0; i < nthreads; i++)
        pthread_join(threads[i], NULL);

    pthread_mutex_destroy(&pool.lock);
    pthread_cond_destroy(&pool.cond);
}

/* ─────────────────────────────────────────────
   Сбор файлов из директории
───────────────────────────────────────────── */
static int collect_dir(const char *dirpath, FileTask *tasks, int max) {
    DIR *d = opendir(dirpath);
    if (!d) { perror(dirpath); return 0; }
    struct dirent *e;
    int n = 0;
    while ((e = readdir(d)) && n < max) {
        char *ext = strrchr(e->d_name, '.');
        if (!ext || strcmp(ext, ".csv")) continue;
        snprintf(tasks[n].filepath, sizeof(tasks[n].filepath),
                 "%s/%s", dirpath, e->d_name);
        strncpy(tasks[n].label, e->d_name, LABEL_LEN - 1);
        n++;
    }
    closedir(d);
    return n;
}

/* ─────────────────────────────────────────────
   Вывод результата
───────────────────────────────────────────── */
static void write_output(const char *outfile) {
    FILE *f = fopen(outfile, "w");
    if (!f) { perror(outfile); return; }

    /* заголовок */
    fprintf(f, "key");
    for (int d = 0; d < g_ndates; d++) fprintf(f, ",%s", g_dates[d]);
    fprintf(f, "\n");

    /* строки */
    for (int k = 0; k < g_nkeys; k++) {
        fprintf(f, "%s", g_keys[k]);
        for (int d = 0; d < g_ndates; d++) {
            int v = map_get(&g_map, g_keys[k], g_dates[d]);
            if      (v == -2) fprintf(f, ",.");   /* нет данных     */
            else if (v == -1) fprintf(f, ",?");   /* unknown clnsig */
            else              fprintf(f, ",%d", v);
        }
        fprintf(f, "\n");
    }
    fclose(f);
}

/* ─────────────────────────────────────────────
   main
───────────────────────────────────────────── */
int main(int argc, char *argv[]) {
    if (argc < 3) {
        fprintf(stderr,
            "Usage:\n"
            "  %s out.csv -d <dir>\n"
            "  %s out.csv file1.csv file2.csv ...\n",
            argv[0], argv[0]);
        return 1;
    }

    /* инициализация хэш-таблицы */
    g_map.buckets = calloc(HASH_SIZE, sizeof(HEntry *));
    pthread_mutex_init(&g_map.lock, NULL);

    static FileTask tasks[MAX_FILES];
    int ntasks = 0;

    if (!strcmp(argv[2], "-d") && argc == 4) {
        ntasks = collect_dir(argv[3], tasks, MAX_FILES);
        printf("Found %d CSV files in '%s'\n", ntasks, argv[3]);
    } else {
        for (int i = 2; i < argc && ntasks < MAX_FILES; i++) {
            strncpy(tasks[ntasks].filepath, argv[i], 511);
            strncpy(tasks[ntasks].label,    argv[i], LABEL_LEN - 1);
            ntasks++;
        }
    }

    if (ntasks == 0) { fprintf(stderr, "No files to process.\n"); return 1; }

    printf("Processing %d files with %d threads...\n", ntasks,
           (ntasks < POOL_SIZE) ? ntasks : POOL_SIZE);

    run_pool(tasks, ntasks);
    write_output(argv[1]);

    printf("Done: %d variants x %d files → %s\n", g_nkeys, g_ndates, argv[1]);
    return 0;
}