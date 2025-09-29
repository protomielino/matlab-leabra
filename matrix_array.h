//due allocazioni — una per i dati, una per i puntatori

#ifndef MATRIX_ARRAY_H_
#define MATRIX_ARRAY_H_

#include <stdlib.h>
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

typedef struct matrix2d_s {
    size_t rows;
    size_t cols;
    void *data;   /* pointer to contiguous data */
    void **rows_ptr; /* pointer to array of row pointers (typed via cast) */
} matrix2d;

/* create typed helper macros */
#define CREATE_MATRIX2(type, name, rows_, cols_)                                \
    type *name##_data = malloc((size_t)(rows_) * (size_t)(cols_) * sizeof(type));\
    type **name = NULL;                                                          \
    if (name##_data) {                                                           \
        name = malloc((size_t)(rows_) * sizeof(type*));                          \
        if (!name) { free(name##_data); name = NULL; }                           \
        else { for (size_t _i = 0; _i < (size_t)(rows_); ++_i)                   \
                    name[_i] = name##_data + _i * (size_t)(cols_); }             \
    }

#define FREE_MATRIX2(name)   \
    do {                     \
        if (name) {          \
            free(name[0]);   \
            free(name);      \
            name = NULL;     \
        }                    \
    } while (0)

/* 3D: data contiguous, plus array of page pointers and row pointers */
#define CREATE_MATRIX3(type, name, P_, R_, C_)                                      \
    type *name##_data = malloc((size_t)(P_)*(size_t)(R_)*(size_t)(C_)*sizeof(type)); \
    type ***name = NULL;                                                              \
    if (name##_data) {                                                                \
        name = malloc((size_t)(P_)*sizeof(type**));                                  \
        if (!name) { free(name##_data); name = NULL; }                               \
        else {                                                                        \
            type **flat_rows = malloc((size_t)(P_)*(size_t)(R_)*sizeof(type*));      \
            if (!flat_rows) { free(name); free(name##_data); name = NULL; }          \
            else {                                                                    \
                for (size_t p = 0; p < (size_t)(P_); ++p) {                          \
                    name[p] = flat_rows + p * (size_t)(R_);                          \
                    for (size_t r = 0; r < (size_t)(R_); ++r)                        \
                        name[p][r] = name##_data + (p*(size_t)(R_) + r)*(size_t)(C_);\
                }                                                                    \
            }                                                                        \
        }                                                                            \
    }

#define FREE_MATRIX3(name)              \
    do {                                \
        if (name) {                     \
            free(name[0]); /* flat_rows */\
            free(name);                 \
            name = NULL;                \
        }                               \
    } while (0)

#endif /* MATRIX_ARRAY_H_ */
