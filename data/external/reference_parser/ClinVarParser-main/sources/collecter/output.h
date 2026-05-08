#ifndef OUTPUT_H
#define OUTPUT_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "hashtable.h"

/*
 * Сброс текущего батча в промежуточный CSV файл.
 * Формат: ID,file0,file1,...,fileN-1
 * Значения: числа от 0 до 4 или -1
 */
static inline int flush_batch(const HashTable *ht,
                               const char **file_names, int n_files,
                               const char *out_path) {
    FILE *f = fopen(out_path, "w");
    if (!f) return -1;

    /* Заголовок */
    fprintf(f, "ID");
    for (int i = 0; i < n_files; i++)
        fprintf(f, ",%s", file_names[i]);
    fprintf(f, "\n");

    /* Данные */
    for (size_t i = 0; i < ht->capacity; i++) {
        const HTEntry *e = &ht->entries[i];
        if (e->id == 0) continue;

        fprintf(f, "%u", e->id);
        for (int fi = 0; fi < n_files; fi++)
            fprintf(f, ",%d", (int)e->clnsig[fi]);
        fprintf(f, "\n");
    }

    fclose(f);
    return 0;
}

/*
 * Объединяем все промежуточные CSV в финальный файл.
 * У каждого батч-файла один и тот же заголовок — пишем его один раз.
 */
static inline int merge_batches(const char **batch_paths, int n_batches,
                                 const char *final_path) {
    FILE *out = fopen(final_path, "w");
    if (!out) return -1;

    int header_written = 0;

    for (int b = 0; b < n_batches; b++) {
        FILE *in = fopen(batch_paths[b], "r");
        if (!in) continue;

        char line[65536];
        int first = 1;
        while (fgets(line, sizeof(line), in)) {
            if (first) {
                first = 0;
                if (!header_written) {
                    fputs(line, out);
                    header_written = 1;
                }
                continue; /* пропускаем заголовок батча */
            }
            fputs(line, out);
        }
        fclose(in);
    }

    fclose(out);
    return 0;
}

#endif /* OUTPUT_H */
