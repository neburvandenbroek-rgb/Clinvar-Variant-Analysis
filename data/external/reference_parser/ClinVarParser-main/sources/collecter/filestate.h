#ifndef FILESTATE_H
#define FILESTATE_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "bitmap.h"

/*
 * FileState — всё состояние одного файла-копии.
 *
 * line_offsets[i] — байтовое смещение начала строки i в копии файла.
 * Строка 0 — заголовок (пропускается при парсинге, всегда помечена в bitmap).
 */

typedef struct {
    char    *orig_path;      /* путь к оригиналу */
    char    *copy_path;      /* путь к копии     */
    size_t  *line_offsets;   /* смещения строк   */
    size_t   n_lines;        /* всего строк (включая заголовок) */
    size_t   n_data_lines;   /* n_lines - 1 (без заголовка)     */
    Bitmap  *bm;             /* bitmap обработанных строк        */
    int      done;           /* файл полностью обработан         */
    int      file_idx;       /* индекс в глобальном массиве файлов */
} FileState;

/* Создать копию файла и построить таблицу смещений строк */
static inline FileState *filestate_create(const char *orig, int idx,
                                          const char *tmp_dir) {
    FileState *fs = (FileState *)calloc(1, sizeof(FileState));
    if (!fs) return NULL;

    fs->file_idx  = idx;
    fs->orig_path = strdup(orig);

    /* Имя копии: tmp_dir/copy_NNN_basename */
    const char *base = strrchr(orig, '/');
    base = base ? base + 1 : orig;
    size_t clen = strlen(tmp_dir) + strlen(base) + 32;
    fs->copy_path = (char *)malloc(clen);
    snprintf(fs->copy_path, clen, "%s/copy_%03d_%s", tmp_dir, idx, base);

    /* Копируем файл */
    {
        FILE *in  = fopen(orig, "rb");
        FILE *out = fopen(fs->copy_path, "wb");
        if (!in || !out) {
            if (in)  fclose(in);
            if (out) fclose(out);
            free(fs->orig_path); free(fs->copy_path); free(fs);
            return NULL;
        }
        char buf[65536];
        size_t n;
        while ((n = fread(buf, 1, sizeof(buf), in)) > 0)
            fwrite(buf, 1, n, out);
        fclose(in); fclose(out);
    }

    /* Строим таблицу смещений */
    {
        FILE *f = fopen(fs->copy_path, "rb");
        if (!f) {
            free(fs->orig_path); free(fs->copy_path); free(fs);
            return NULL;
        }

        size_t cap = 4096;
        fs->line_offsets = (size_t *)malloc(cap * sizeof(size_t));
        fs->n_lines = 0;

        long pos = 0;
        int c;
        fs->line_offsets[fs->n_lines++] = 0;

        while ((c = fgetc(f)) != EOF) {
            pos++;
            if (c == '\n') {
                if (fs->n_lines >= cap) {
                    cap *= 2;
                    fs->line_offsets = (size_t *)realloc(fs->line_offsets,
                                                         cap * sizeof(size_t));
                }
                fs->line_offsets[fs->n_lines++] = (size_t)pos;
            }
        }
        fclose(f);

        /* Последний элемент может указывать за конец файла — это ок */
        fs->n_data_lines = fs->n_lines > 1 ? fs->n_lines - 1 : 0;
    }

    /* Bitmap: одна позиция на каждую строку данных (без заголовка) */
    fs->bm = bitmap_create(fs->n_data_lines);
    fs->done = (fs->n_data_lines == 0);
    return fs;
}

static inline void filestate_free(FileState *fs) {
    if (!fs) return;
    free(fs->orig_path);
    free(fs->copy_path);
    free(fs->line_offsets);
    bitmap_free(fs->bm);
    free(fs);
}

/* Проверить — остались ли необработанные строки */
static inline int filestate_is_done(FileState *fs) {
    if (fs->done) return 1;
    fs->done = bitmap_all_set(fs->bm);
    return fs->done;
}

#endif /* FILESTATE_H */
