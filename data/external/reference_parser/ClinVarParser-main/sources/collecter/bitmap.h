#ifndef BITMAP_H
#define BITMAP_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/*
 * Bitmap — один бит на строку файла.
 * 1 = строка уже обработана (пропускать при следующем проходе).
 */
typedef struct {
    uint8_t *bits;
    size_t   n_bits;   /* сколько строк покрываем */
} Bitmap;

static inline Bitmap *bitmap_create(size_t n_lines) {
    Bitmap *bm = (Bitmap *)malloc(sizeof(Bitmap));
    if (!bm) return NULL;
    bm->n_bits = n_lines;
    size_t n_bytes = (n_lines + 7) / 8;
    bm->bits = (uint8_t *)calloc(n_bytes, 1);
    if (!bm->bits) { free(bm); return NULL; }
    return bm;
}

static inline void bitmap_free(Bitmap *bm) {
    if (bm) { free(bm->bits); free(bm); }
}

/* Пометить строку как обработанную */
static inline void bitmap_set(Bitmap *bm, size_t line) {
    if (line < bm->n_bits)
        bm->bits[line / 8] |= (uint8_t)(1u << (line % 8));
}

/* Проверить — обработана ли строка */
static inline int bitmap_get(const Bitmap *bm, size_t line) {
    if (line >= bm->n_bits) return 0;
    return (bm->bits[line / 8] >> (line % 8)) & 1;
}

/* Все ли биты выставлены (файл полностью обработан)? */
static inline int bitmap_all_set(const Bitmap *bm) {
    if (bm->n_bits == 0) return 1;
    size_t full_bytes = bm->n_bits / 8;
    for (size_t i = 0; i < full_bytes; i++)
        if (bm->bits[i] != 0xFF) return 0;
    size_t rem = bm->n_bits % 8;
    if (rem) {
        uint8_t mask = (uint8_t)((1u << rem) - 1u);
        if ((bm->bits[full_bytes] & mask) != mask) return 0;
    }
    return 1;
}

/* Расширить bitmap если файл вырос (новых строк добавилось) */
static inline int bitmap_grow(Bitmap *bm, size_t new_n_lines) {
    if (new_n_lines <= bm->n_bits) return 0;
    size_t new_bytes = (new_n_lines + 7) / 8;
    size_t old_bytes = (bm->n_bits  + 7) / 8;
    uint8_t *nb = (uint8_t *)realloc(bm->bits, new_bytes);
    if (!nb) return -1;
    memset(nb + old_bytes, 0, new_bytes - old_bytes);
    bm->bits   = nb;
    bm->n_bits = new_n_lines;
    return 0;
}

#endif /* BITMAP_H */
