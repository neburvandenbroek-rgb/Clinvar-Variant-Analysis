#ifndef WORKER_H
#define WORKER_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include "clnsig.h"
#include "hashtable.h"
#include "filestate.h"

/*
 * Каждый поток получает WorkerArgs и обрабатывает диапазон строк данных
 * [line_start, line_end) из fs->copy_path.
 *
 * Алгоритм:
 *   1. Открыть файл, seek к fs->line_offsets[line_start + 1]  (+1 — заголовок)
 *   2. Читать строки последовательно
 *   3. Для каждой строки:
 *      - если bitmap уже выставлен — пропустить
 *      - парсить ID и CLNSIG
 *      - вызвать ht_insert:
 *          ret = 1  → новый, выставить bitmap
 *          ret = 0  → дубликат в этом файле, выставить bitmap
 *          ret = -1 → таблица полна, оставить строку (bitmap не трогать)
 */

typedef struct {
    FileState  *fs;
    HashTable  *ht;
    size_t      line_start;   /* индекс первой строки данных (0-based) */
    size_t      line_end;     /* индекс последней строки данных (exclusive) */
    size_t      processed;    /* счётчик обработанных строк (out) */
    size_t      skipped_full; /* строк пропущено из-за полной таблицы (out) */
} WorkerArgs;

/*
 * Парсим одну CSV строку формата:
 * CHROM,POS,ID,REF,ALT,CLNSIG,CLNVC
 * Нужны поля 2 (ID, 0-based) и 5 (CLNSIG).
 */
static inline int parse_row(const char *line, uint32_t *out_id, int8_t *out_sig) {
    /* Пропускаем 2 запятые до ID */
    const char *p = line;
    int commas = 0;
    while (*p && commas < 2) {
        if (*p == ',') commas++;
        p++;
    }
    if (!*p) return -1;

    char *end;
    unsigned long id = strtoul(p, &end, 10);
    if (end == p) return -1;
    *out_id = (uint32_t)id;

    /* Пропускаем ещё 3 запятые до CLNSIG (поле 5) */
    p = end;
    commas = 0;
    while (*p && commas < 3) {
        if (*p == ',') commas++;
        p++;
    }
    if (!*p) return -1;

    /* Обрезаем до запятой или \n */
    char sig_buf[128];
    size_t i = 0;
    while (*p && *p != ',' && *p != '\n' && *p != '\r' && i < sizeof(sig_buf)-1)
        sig_buf[i++] = *p++;
    sig_buf[i] = '\0';

    *out_sig = (int8_t)parse_clnsig(sig_buf);
    return 0;
}

static void *worker_thread(void *arg) {
    WorkerArgs *a = (WorkerArgs *)arg;
    FileState  *fs = a->fs;
    HashTable  *ht = a->ht;

    FILE *f = fopen(fs->copy_path, "r");
    if (!f) return NULL;

    /* Перейти к нужной строке данных (line_start).
     * Строка данных 0 → смещение line_offsets[1] (пропускаем заголовок). */
    size_t file_line = a->line_start + 1;  /* +1 заголовок */
    if (file_line >= fs->n_lines) { fclose(f); return NULL; }

    if (fseek(f, (long)fs->line_offsets[file_line], SEEK_SET) != 0) {
        fclose(f); return NULL;
    }

    char line[4096];
    size_t data_line = a->line_start;

    while (data_line < a->line_end) {
        if (!fgets(line, sizeof(line), f)) break;

        /* Пустая строка или заголовок — пропускаем */
        if (line[0] == '\n' || line[0] == '\r' || line[0] == '\0') {
            data_line++;
            continue;
        }

        /* Если уже обработана в предыдущем батче */
        if (bitmap_get(fs->bm, data_line)) {
            data_line++;
            continue;
        }

        uint32_t id  = 0;
        int8_t   sig = CLNSIG_UNKNOWN;

        if (parse_row(line, &id, &sig) != 0) {
            /* Невалидная строка — помечаем как обработанную */
            bitmap_set(fs->bm, data_line);
            data_line++;
            continue;
        }

        int ret = ht_insert(ht, id, fs->file_idx, sig);
        if (ret == 1 || ret == 0) {
            /* Новый или дубликат — помечаем */
            bitmap_set(fs->bm, data_line);
            a->processed++;
        } else {
            /* Таблица полна — оставляем для следующего батча */
            a->skipped_full++;
        }

        data_line++;
    }

    fclose(f);
    return NULL;
}

/*
 * Запустить N потоков для одного файла.
 * Возвращает число строк, пропущенных из-за полной таблицы.
 */
static inline size_t process_file(FileState *fs, HashTable *ht, int n_threads) {
    if (filestate_is_done(fs)) return 0;

    /* Считаем необработанные строки */
    size_t remaining = 0;
    for (size_t i = 0; i < fs->n_data_lines; i++)
        if (!bitmap_get(fs->bm, i)) remaining++;

    if (remaining == 0) { fs->done = 1; return 0; }

    /* Делим необработанные строки между потоками.
     * Каждый поток получает диапазон [line_start, line_end) по всем строкам,
     * но внутри просто скипает помеченные — так сохраняем корректность seek. */
    size_t chunk = (fs->n_data_lines + (size_t)n_threads - 1) / (size_t)n_threads;

    pthread_t    *threads = (pthread_t   *)malloc((size_t)n_threads * sizeof(pthread_t));
    WorkerArgs   *args    = (WorkerArgs  *)calloc((size_t)n_threads, sizeof(WorkerArgs));

    for (int t = 0; t < n_threads; t++) {
        args[t].fs         = fs;
        args[t].ht         = ht;
        args[t].line_start = (size_t)t * chunk;
        args[t].line_end   = args[t].line_start + chunk;
        if (args[t].line_end > fs->n_data_lines)
            args[t].line_end = fs->n_data_lines;
        pthread_create(&threads[t], NULL, worker_thread, &args[t]);
    }

    size_t total_skipped = 0;
    for (int t = 0; t < n_threads; t++) {
        pthread_join(threads[t], NULL);
        total_skipped += args[t].skipped_full;
    }

    free(threads);
    free(args);
    return total_skipped;
}

#endif /* WORKER_H */
