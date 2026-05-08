#ifndef HASHTABLE_H
#define HASHTABLE_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include "clnsig.h"

/*
 * Хэш-таблица с открытой адресацией (linear probing).
 *
 * Каждая запись хранит:
 *   - id        : uint32_t  (0 = пустой слот)
 *   - clnsig    : int8_t[]  — по одному значению на каждый файл, default -1
 *
 * Размер таблицы фиксирован на весь батч (capacity = batch_size * 2, степень 2).
 * Мьютекс защищает вставку/обновление.
 */

#define HT_EMPTY_ID  0u   /* 0 не является валидным ID в ClinVar */

typedef struct {
    uint32_t  id;
    int8_t   *clnsig;   /* размер = n_files */
} HTEntry;

typedef struct {
    HTEntry      *entries;
    size_t        capacity;   /* размер массива (степень 2) */
    size_t        count;      /* текущее число занятых слотов */
    size_t        limit;      /* batch — максимум уникальных ID */
    int           n_files;
    pthread_mutex_t lock;
} HashTable;

/* Создать таблицу под limit уникальных записей, n_files файлов */
static inline HashTable *ht_create(size_t limit, int n_files) {
    HashTable *ht = (HashTable *)calloc(1, sizeof(HashTable));
    if (!ht) return NULL;

    /* capacity — ближайшая степень 2, не меньше limit*2 */
    size_t cap = 1;
    while (cap < limit * 2) cap <<= 1;

    ht->entries  = (HTEntry *)calloc(cap, sizeof(HTEntry));
    if (!ht->entries) { free(ht); return NULL; }

    /* Выделяем clnsig-массивы одним блоком */
    int8_t *sig_pool = (int8_t *)malloc(cap * (size_t)n_files);
    if (!sig_pool) { free(ht->entries); free(ht); return NULL; }
    memset(sig_pool, -1, cap * (size_t)n_files);

    for (size_t i = 0; i < cap; i++)
        ht->entries[i].clnsig = sig_pool + i * n_files;

    ht->capacity = cap;
    ht->count    = 0;
    ht->limit    = limit;
    ht->n_files  = n_files;
    pthread_mutex_init(&ht->lock, NULL);
    return ht;
}

static inline void ht_free(HashTable *ht) {
    if (!ht) return;
    /* sig_pool начинается с entries[0].clnsig */
    if (ht->capacity > 0 && ht->entries[0].clnsig)
        free(ht->entries[0].clnsig);
    free(ht->entries);
    pthread_mutex_destroy(&ht->lock);
    free(ht);
}

/* Сбросить таблицу (не освобождая память) для следующего батча */
static inline void ht_reset(HashTable *ht) {
    size_t total = ht->capacity * (size_t)ht->n_files;
    int8_t *pool = ht->entries[0].clnsig;
    /* Сохраняем указатели clnsig */
    int8_t **ptrs = (int8_t **)malloc(ht->capacity * sizeof(int8_t *));
    for (size_t i = 0; i < ht->capacity; i++) ptrs[i] = ht->entries[i].clnsig;
    memset(ht->entries, 0, ht->capacity * sizeof(HTEntry));
    memset(pool, -1, total);
    for (size_t i = 0; i < ht->capacity; i++) ht->entries[i].clnsig = ptrs[i];
    free(ptrs);
    ht->count = 0;
}

/*
 * Вставить или обновить запись.
 * Возвращает:
 *   1  — новый ID добавлен
 *   0  — ID уже существовал, clnsig[file_idx] обновлён (или уже был)
 *  -1  — таблица полная (не добавлено)
 *
 * Потокобезопасно.
 */
static inline int ht_insert(HashTable *ht, uint32_t id, int file_idx, int8_t sig) {
    if (id == HT_EMPTY_ID) return 0;

    pthread_mutex_lock(&ht->lock);

    size_t mask = ht->capacity - 1;
    /* FNV-1a для uint32 */
    size_t h = ((size_t)id * 2654435761u) & mask;

    for (size_t i = 0; i < ht->capacity; i++) {
        size_t idx = (h + i) & mask;
        HTEntry *e = &ht->entries[idx];

        if (e->id == HT_EMPTY_ID) {
            /* Пустой слот — но сначала проверяем лимит */
            if (ht->count >= ht->limit) {
                pthread_mutex_unlock(&ht->lock);
                return -1;
            }
            e->id = id;
            e->clnsig[file_idx] = sig;
            ht->count++;
            pthread_mutex_unlock(&ht->lock);
            return 1;
        }
        if (e->id == id) {
            /* Уже есть — пишем только если слот ещё -1 */
            if (e->clnsig[file_idx] == -1)
                e->clnsig[file_idx] = sig;
            pthread_mutex_unlock(&ht->lock);
            return 0;
        }
    }

    pthread_mutex_unlock(&ht->lock);
    return -1; /* не должно случиться при load factor < 0.5 */
}

/* Проверить — есть ли ID в таблице (без блокировки, только для чтения после фазы записи) */
static inline int ht_exists(const HashTable *ht, uint32_t id) {
    if (id == HT_EMPTY_ID) return 0;
    size_t mask = ht->capacity - 1;
    size_t h    = ((size_t)id * 2654435761u) & mask;
    for (size_t i = 0; i < ht->capacity; i++) {
        size_t idx = (h + i) & mask;
        if (ht->entries[idx].id == HT_EMPTY_ID) return 0;
        if (ht->entries[idx].id == id)           return 1;
    }
    return 0;
}

#endif /* HASHTABLE_H */
