/* SPDX-License-Identifier: GPL-3.0-only */
/* 160 ms block codec using Codec2 700C spectral analysis and synthesis. */
#include <assert.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rsvc.h"
#include "../quantise.h"
#include "spectral_core.h"
#include "../spectral/mbest.h"
#include "shape_20ms.h"
#include "extra_gain_tables.h"
#include "shape_voicing_tables.h"
#include "block_shape_tables.h"
#include "block_refinement_tables.h"
#include "short_uv_shape.h"
#include "block_full_refinement_tables.h"
#ifdef BLOCK_MIXED_EXCITATION
#include "highband_periodicity.h"
#endif
#ifdef BLOCK_TRAINED_REFINEMENT
#include "block_actual_refinement_tables.h"
#endif
#ifdef BLOCK_CONDITIONED_FINE
#include "block_conditioned_fine.h"
#endif

#ifdef BLOCK_INFER_VOICING
#include "inferred_voicing.h"
#endif

#ifdef BLOCK_DENSE_NOISE
void gain32_enable_dense_gaussian(void);
#endif

#ifndef BLOCK_FRAME_COUNT
#define BLOCK_FRAME_COUNT 4
#endif

_Static_assert(BLOCK_FRAME_COUNT == 4 || BLOCK_FRAME_COUNT == 6 || BLOCK_FRAME_COUNT == 8,
               "unsupported block timing");

enum {
    FRAMES = BLOCK_FRAME_COUNT, FRAME_SAMPLES = 320, HOPS = 4,
    BLOCK_SAMPLES = FRAMES * FRAME_SAMPLES,
    BLOCK_BITS = FRAMES * 24,
    BLOCK_BYTES = BLOCK_BITS / 8,
    GRID = NEWAMP1_GRID29_K, SHAPE_DIM = 2 * GRID, MAX_REFINEMENT = 4
};

enum Allocation {
    CONTROL, EVEN_SHAPE, TRANSIENT_SHAPE, TRANSIENT_GAIN, FOCUSED_SHAPE, HYBRID_SHAPE, HYBRID_GAIN,
    ENTROPY_SHAPE, ENTROPY_GAIN, ENTROPY_SPLIT, ENTROPY_VOICING, ENTROPY_MID_PITCH,
    COARSE_EXACT, COARSE_NEAR, COARSE_GUIDED, COARSE_QUARTER_TIME, COARSE_QUARTER_SPECTRUM,
    COARSE_TRAJECTORY_FIT, COARSE_TRAJECTORY_ATTACK, COARSE_TRAJECTORY_LEVEL,
    COARSE_GAIN_SEARCH, COARSE_GAIN_SEARCH_RATE, COARSE_GAIN_SEARCH_COMPACT,
    COARSE_SPECTRAL_RERANK, COARSE_SPECTRAL_TRAJECTORY,
    COARSE_PITCH_SEARCH, COARSE_PITCH_SEARCH_RATE,
    COARSE_GAIN_REFINEMENT_SEARCH, COARSE_GAIN_REFINEMENT_JOINT,
    COARSE_DETAIL_UNVOICED, COARSE_DETAIL_MOTION,
    COARSE_CONTEXT, COARSE_CONTEXT_RANKED, COARSE_REFIT, COARSE_REFIT_MOTION,
    COARSE_EXCITATION_LEVEL, COARSE_EXCITATION_HALVES,
    COARSE_FINE_PITCH, COARSE_FINE_CONTEXT, COARSE_PACKET_SHAPE, COARSE_PACKET_SLOPES,
    COARSE_QUARTER_BOOK, COARSE_QUARTER_WIDE, COARSE_VOICING_SEARCH, COARSE_VOICING_RELEASE,
    COARSE_PREFIX_REFIT, COARSE_PREFIX_CONTEXT, COARSE_VOICING_GAP, COARSE_VOICING_DELAY,
    COARSE_QUARTER_RETIME, COARSE_GAIN_VOICING_BANDS, COARSE_GAIN_SALIENCE_BANDS,
    COARSE_GAIN_BAND_ENERGY, COARSE_GAIN_NPP_SOFT, COARSE_GAIN_NPP_CONSONANTS,
    COARSE_GAIN_JOINT_TAIL, COARSE_GAIN_JOINT_PROFILE, COARSE_GAIN_MATRIX,
    COARSE_GAIN_MATRIX_ANCHORS, COARSE_GAIN_QUARTER_PREDICTION, COARSE_GAIN_JOINT_VECTOR,
    COARSE_GAIN_JOINT_VECTOR_MOTION, COARSE_GAIN_PITCH_TRIPLET, COARSE_GAIN_PITCH_TRIPLET_NEAR,
    COARSE_GAIN_PITCH_TRIPLET_MIXED, COARSE_GAIN_SUBFRAME_SOFT, COARSE_GAIN_SUBFRAME_WIDE,
    COARSE_GAIN_SUBFRAME_LATE, COARSE_GAIN_SHORT_UV, COARSE_GAIN_ATTACK_SHAPE,
    COARSE_GAIN_SPECTRAL_MOTION, COARSE_GAIN_SPECTRAL_PRIORITY, COARSE_GAIN_SUBFRAME_PREDICT_TRACE,
    COARSE_GAIN_SHAPE_INDEX_TRACE, COARSE_GAIN_SHAPE_PREFIX_GLOBAL, COARSE_GAIN_SHAPE_PREFIX_MIXED,
    COARSE_GAIN_SHAPE_PREFIX_BOTH, COARSE_GAIN_SHAPE_PREFIX_RD, COARSE_GAIN_SHAPE_PREFIX_RD_WIDE,
    COARSE_GAIN_SHAPE_PREFIX_QUIET, COARSE_GAIN_SHAPE_PREFIX_QUIET_SPECTRUM, COARSE_GAIN_SHAPE_PREFIX_QUIET_WIDE,
    COARSE_GAIN_SHAPE_PREFIX_FINE_BY_GAIN, COARSE_GAIN_SHAPE_PREFIX_CHOICE,
    COARSE_GAIN_SHAPE_PREFIX_RD_QUIET, COARSE_GAIN_SHAPE_PREFIX_RD_FINE,
    COARSE_GAIN_TIMING_MIDDLE, COARSE_GAIN_TIMING_EDGE, COARSE_GAIN_TIMING_SEQUENCE,
    COARSE_GAIN_TIMING_GAP, COARSE_GAIN_TIMING_LEVEL, COARSE_GAIN_TIMING_JOINT,
    COARSE_GAIN_SPECTRUM_BOUNDED, COARSE_GAIN_SPECTRUM_MONOTONE,
    COARSE_GAIN_SPECTRUM_HIGH_PITCH, COARSE_GAIN_SPECTRUM_NOISE_POWER,
    COARSE_GAIN_NPP_BYPASS, COARSE_GAIN_NPP_NOISE_FLOOR,
    COARSE_GAIN_FACTOR_TIME, COARSE_GAIN_FACTOR_MOTION, COARSE_GAIN_FACTOR_COMMON,
    COARSE_GAIN_FACTOR_ADAPTIVE, COARSE_GAIN_FACTOR_UNVOICED, COARSE_GAIN_FACTOR_VOICED,
    COARSE_GAIN_FACTOR_BANDS, COARSE_GAIN_FACTOR_HIGH, COARSE_GAIN_FACTOR_LOW,
    COARSE_GAIN_FACTOR_TIME_REFIT, COARSE_GAIN_FACTOR_MOTION_REFIT,
    COARSE_GAIN_FACTOR_ADAPTIVE_REFIT, COARSE_GAIN_FACTOR_UNVOICED_REFIT,
    COARSE_GAIN_FACTOR_VOICED_REFIT, COARSE_GAIN_FACTOR_BANDS_REFIT,
    COARSE_GAIN_FACTOR_UNVOICED_MOTION, COARSE_GAIN_FACTOR_UNVOICED_COMMON,
    COARSE_GAIN_FACTOR_UNVOICED_ADAPTIVE, COARSE_GAIN_FACTOR_UNVOICED_BANDS,
    COARSE_GAIN_FACTOR_UNVOICED_HIGH,
    COARSE_GAIN_PROJECTED_VOICED, COARSE_GAIN_PROJECTED_UNVOICED_20,
    COARSE_GAIN_PROJECTED_UNVOICED_24, COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN,
    COARSE_GAIN_PROJECTED_UNVOICED_REFIT, COARSE_GAIN_PROJECTED_UNVOICED_TRANSITIONS,
    COARSE_GAIN_PROJECTED_VOICED_PRIORITY, COARSE_GAIN_PROJECTED_VOICED_SHAPE,
    COARSE_GAIN_PROJECTED_VOICED_REFIT,
    COARSE_GAIN_PROJECTED_SEARCH_FINE, COARSE_GAIN_PROJECTED_SEARCH_COARSE, COARSE_GAIN_PROJECTED_SEARCH_CONTRAST,
    COARSE_GAIN_PROJECTED_UNVOICED_32,
    COARSE_GAIN_PROJECTED_SMALL, COARSE_GAIN_PROJECTED_WIDE,
    COARSE_GAIN_PACKET_PREDICT_VOICED, COARSE_GAIN_PACKET_PREDICT_UNVOICED,
    COARSE_GAIN_PACKET_PREDICT_BOTH, COARSE_GAIN_PACKET_PREDICT_STRONG,
    COARSE_GAIN_PACKET_PREDICT_MOTION, COARSE_GAIN_PACKET_PREDICT_RESIDUAL,
    COARSE_GAIN_PACKET_PREDICT_ADAPTIVE, COARSE_GAIN_PACKET_PREDICT_ADAPTIVE_UV,
    COARSE_GAIN_PACKET_PREDICT_TRACE, COARSE_GAIN_PACKET_PREDICT_FITTED,
    COARSE_GAIN_PACKET_PREDICT_FITTED_VOICED, COARSE_GAIN_PACKET_PREDICT_FITTED_UV,
    COARSE_GAIN_PACKET_PREDICT_FITTED_SCALED, COARSE_GAIN_PACKET_PREDICT_FITTED_EARLY,
    COARSE_GAIN_PACKET_PREDICT_FITTED_EARLY_UV,
    COARSE_GAIN_PACKET_PREDICT_FACTOR_UV, COARSE_GAIN_PACKET_PREDICT_FACTOR_FITTED_UV,
    COARSE_GAIN_DECODED_ANCHORS, COARSE_GAIN_DECODED_TRAJECTORY, COARSE_GAIN_DECODED_UNVOICED,
    COARSE_GAIN_DECODED_RAW, COARSE_GAIN_DECODED_CONTRAST, COARSE_GAIN_DECODED_LOW_COST,
    COARSE_GAIN_INNOVATION_BALANCED, COARSE_GAIN_INNOVATION_COMMON, COARSE_GAIN_INNOVATION_MOTION,
    COARSE_GAIN_INNOVATION_ADAPTIVE, COARSE_GAIN_INNOVATION_BANDS, COARSE_GAIN_INNOVATION_ANCHORS,
    COARSE_GAIN_INNOVATION_JOINT, COARSE_GAIN_INNOVATION_JOINT_END
};

struct frame {
    int voiced, gain, pitch, first, second, refinement, gain_extra, full_shape;
#ifdef BLOCK_JOINT_PITCH_GAIN
    unsigned joint_pitch_gain;
#endif
    int pitch_detail;
    int wave_hint;
    int quarter_gap;
    int excitation;
    int unvoiced_hop;
    int voicing_mask, level_hop, level_delta;
    int refinement_group;
    int fine_group;
#ifdef BLOCK_QUIET_SHAPES
    int skip_shape, secondary_shape;
#endif
#ifdef BLOCK_PACKET_PREDICTION
    float spectrum_prediction[SHAPE_DIM], innovation_scale;
#endif
    unsigned observed_voicing;
    float observed_mid_pitch, pitch_observations[HOPS], highband_period[HOPS];
    float observed_end_pitch;
    float shape[SHAPE_DIM], level[2], base_error;
    float quarter[2][GRID], quarter_level[2];
};

static int skips_spectrum(const struct frame *frame)
{
#ifdef BLOCK_QUIET_SHAPES
    return frame->skip_shape;
#else
    (void)frame;
    return 0;
#endif
}

static int has_secondary_spectrum(const struct frame *frame)
{
#ifdef BLOCK_QUIET_SHAPES
    return frame->secondary_shape;
#else
    (void)frame;
    return 0;
#endif
}


static float monotone_slope(float first, float second)
{
    return first * second > 0.0f ? 2.0f * first * second / (first + second) : 0.0f;
}

static float limit_spectrum(float value, float low, float high)
{
    return fminf(high, fmaxf(low, value));
}

#ifdef BLOCK_VOICED_SPECTRAL_REFIT
#include "block_voiced_spectral_refit.h"
#endif

static const struct spectral_codebook *shape_books(const struct frame *frame, enum Allocation mode)
{
#ifdef BLOCK_VOICED_SPECTRAL_REFIT
    if (mode == COARSE_GAIN_PROJECTED_VOICED_REFIT && frame->voiced)
        return voiced_refit_books[frame->full_shape];
#endif
#ifdef BLOCK_CONDITIONED_FINE
    if (frame->fine_group)
        return fine_conditioned_books[frame->voiced][frame->fine_group - 1];
#endif
    return (mode == CONTROL || frame->full_shape ? shape_voicing_books : shape_block_books) +
           (frame->voiced ? 0 : 2);
}

#ifdef BLOCK_COMPACT_COARSE
#ifdef BLOCK_Q8_COARSE
typedef int16_t coarse_sample;
#else
typedef float coarse_sample;
#endif

static bool coarse_has_two_anchors(const struct spectral_codebook *book)
{
    return book->m == 512;
}

static const coarse_sample *stored_coarse_row(const struct spectral_codebook *book, int index)
{
#ifdef BLOCK_Q8_COARSE
    const coarse_sample *bank = book->m == 512 ? shape_voicing_0 : shape_voicing_2;
    return bank + (coarse_has_two_anchors(book) ? SHAPE_DIM : GRID) * index;
#else
    return book->cb + GRID * index;
#endif
}

static float coarse_scale(const struct spectral_codebook *book, int index)
{
#ifdef BLOCK_BFP_COARSE
    static const float scales[] = {
        0x1p0f, 0x1p-1f, 0x1p-2f, 0x1p-3f, 0x1p-4f, 0x1p-5f, 0x1p-6f, 0x1p-7f,
        0x1p-8f, 0x1p-9f, 0x1p-10f, 0x1p-11f, 0x1p-12f, 0x1p-13f, 0x1p-14f
    };
    const uint8_t *exponents = book->m == 512 ? shape_voicing_0_exponents : shape_voicing_2_exponents;
    return scales[exponents[index]];
#else
    (void)book;
    (void)index;
#ifdef BLOCK_Q8_COARSE
    return 1.0f / 256.0f;
#else
    return 1.0f;
#endif
#endif
}
#endif

static const float *coarse_codeword(const struct spectral_codebook *book, int index, float expanded[SHAPE_DIM])
{
#ifdef BLOCK_COMPACT_COARSE
    if (book->k == GRID) {
        const coarse_sample *endpoint = stored_coarse_row(book, index);
        const float scale = coarse_scale(book, index);
        const bool two_anchors = coarse_has_two_anchors(book);
        for (int k = 0; k < GRID; k++) {
            const float value = scale * endpoint[k];
            expanded[k] = two_anchors ? value : 0.8f * value;
            expanded[GRID + k] = two_anchors ? scale * endpoint[GRID + k] : value;
        }
        return expanded;
    }
#else
    (void)expanded;
#endif
    return book->cb + SHAPE_DIM * index;
}

static void search_coarse_codebook(const struct spectral_codebook *book, float shape[SHAPE_DIM],
                                   float weights[SHAPE_DIM], struct MBEST *best, int indices[MBEST_STAGES])
{
#ifdef BLOCK_COMPACT_COARSE
    if (book->k == GRID) {
        const bool two_anchors = coarse_has_two_anchors(book);
        for (int row = 0; row < book->m; row++) {
            const coarse_sample *endpoint = stored_coarse_row(book, row);
            const float scale = coarse_scale(book, row);
            float error = 0.0f;
            for (int k = 0; k < GRID; k++) {
                const float midpoint = (two_anchors ? 1.0f : 0.8f) * (scale * endpoint[k]);
                const float delta = midpoint - shape[k];
                error += delta * weights[k] * delta * weights[k];
            }
            if (error >= best->list[best->entries - 1].error)
                continue;
            for (int k = 0; k < GRID; k++) {
                const int j = GRID + k;
                const float delta = scale * endpoint[two_anchors ? j : k] - shape[j];
                error += delta * weights[j] * delta * weights[j];
            }
            indices[0] = row;
            rsvc_spectral_mbest_insert(best, indices, error);
        }
        return;
    }
#endif
    rsvc_spectral_search_weighted(book->cb, shape, weights, SHAPE_DIM, book->m, best, indices);
}

#ifdef BLOCK_COMPACT_COARSE
static void search_fine_codebook(const struct spectral_codebook *book, const float target[SHAPE_DIM],
                                 const float weights[SHAPE_DIM], struct MBEST *best, int indices[MBEST_STAGES])
{
    float cutoff = best->list[0].error;
    for (int row = 0; row < book->m; row++) {
        const float *entry = book->cb + row * SHAPE_DIM;
        float error = 0.0f;
        int coordinate = 0;
        while (coordinate < SHAPE_DIM && error < cutoff) {
            const int remaining = SHAPE_DIM - coordinate;
            const int end = coordinate + (remaining < 16 ? remaining : 16);
            for (; coordinate < end; coordinate++) {
                const float delta = entry[coordinate] - target[coordinate];
                const float weight = weights[coordinate];
                error += delta * weight * delta * weight;
            }
        }
        if (coordinate == SHAPE_DIM && error < cutoff) {
            indices[0] = row;
            rsvc_spectral_mbest_insert(best, indices, error);
            cutoff = error;
        }
    }
}
#endif

static void shape_weights(const rsvc_spectral_core *c2, float weights[SHAPE_DIM])
{
    for (int i = 0; i < GRID; i++) {
        const float hz = c2->rate_K_sample_freqs_kHz[i];
        const float emphasis = fminf((hz - 0.35f) / 1.15f, (3.7f - hz) / 2.2f);
        weights[i] = weights[GRID + i] = 1.0f + 0.65f * fminf(1.0f, fmaxf(0.0f, emphasis));
    }
}

static int nearest(const float book[], int count, const float target[], float weights[], int dims)
{
    float best = INFINITY;
    int result = 0;
    for (int row = 0; row < count; row++) {
        float error = 0.0f;
        for (int coordinate = 0; coordinate < dims; coordinate++) {
            const float delta = (book[row*dims+coordinate] - target[coordinate]) * weights[coordinate];
            error += delta * delta;
        }
        if (error < best) {
            result = row;
            best = error;
        }
    }
    return result;
}

#ifdef BLOCK_FACTORED_SHAPE
static int factored_shape_mode(enum Allocation mode);
#endif
#if defined(BLOCK_FACTORED_SHAPE) || defined(BLOCK_PREDICTIVE_INNOVATIONS)
#include "block_factored_shape.h"
#endif
#ifdef BLOCK_PREDICTIVE_INNOVATIONS
#include "block_innovation_books.h"
#include "block_joint_innovations.h"

static int innovation_book_mode(enum Allocation mode)
{
    return mode >= COARSE_GAIN_INNOVATION_BALANCED && mode <= COARSE_GAIN_INNOVATION_JOINT_END;
}

static const int8_t *joint_innovation_book(const struct spectral_codebook *book, enum Allocation mode)
{
    const int end_weighted = mode == COARSE_GAIN_INNOVATION_JOINT_END;
    return packet_joint_innovations[end_weighted][book->log2m - 9];
}

static float joint_innovation_scale(const struct spectral_codebook *book, enum Allocation mode)
{
    return packet_joint_innovation_scales[mode == COARSE_GAIN_INNOVATION_JOINT_END][book->log2m - 9];
}

static int search_joint_innovation(const struct spectral_codebook *book, enum Allocation mode,
                                   const float target[SHAPE_DIM], const float weights[SHAPE_DIM])
{
    const int8_t *table = joint_innovation_book(book, mode);
    const float scale = joint_innovation_scale(book, mode);
    float scaled[SHAPE_DIM], metric[SHAPE_DIM];
    for (int k = 0; k < SHAPE_DIM; k++) {
        scaled[k] = target[k] / scale;
        metric[k] = weights[k] * (mode == COARSE_GAIN_INNOVATION_JOINT_END && k >= GRID ? 1.20f : 1.0f);
    }
    float best = INFINITY;
    int index = 0;
    for (int j = 0; j < book->m; j++) {
        const int8_t *row = table + j * SHAPE_DIM;
        float error = 0.0f;
        for (int k = 0; k < SHAPE_DIM && error < best; k++) {
            const float delta = (scaled[k] - row[k]) * metric[k];
            error += delta * delta;
        }
        if (error < best) {
            best = error;
            index = j;
        }
    }
    return index;
}

static struct shape_factorization innovation_factors(const struct spectral_codebook *book,
                                                       const struct frame *frame, enum Allocation mode)
{
    struct shape_factorization result;
    result.method = mode == COARSE_GAIN_INNOVATION_BANDS ? FACTOR_FREQUENCY :
                    mode == COARSE_GAIN_INNOVATION_ANCHORS ? FACTOR_ANCHOR : FACTOR_TIME;
    int primary_bits = (book->log2m + 1) / 2;
    if (mode == COARSE_GAIN_INNOVATION_COMMON)
        primary_bits++;
    if (mode == COARSE_GAIN_INNOVATION_MOTION)
        primary_bits--;
    if (mode == COARSE_GAIN_INNOVATION_ADAPTIVE)
        primary_bits += frame->refinement_group == 2 ? -1 : 1;
    result.width[0] = primary_bits;
    result.width[1] = book->log2m - primary_bits;
    result.dimensions[0] = result.method == FACTOR_FREQUENCY ? 2 * FACTOR_SPLIT : GRID;
    result.dimensions[1] = result.method == FACTOR_FREQUENCY ? 2 * (GRID - FACTOR_SPLIT) : GRID;
    for (int j = 0; j < 2; j++)
        result.table[j] = packet_innovation_books[result.method][j][result.width[j] - 3];
    return result;
}
#endif
#ifdef BLOCK_PROJECTED_SHAPE
#include "block_projected_shape.h"
#endif

#include "learned_fine_tables.h"

static int learned_fine_bank(const struct frame *frame)
{
    return 2 * !frame->full_shape + !frame->voiced;
}

static const float *fine_codeword(const struct spectral_codebook *book, const struct frame *frame,
                                  enum Allocation mode, float expanded[SHAPE_DIM])
{
    const float *values = NULL;
#ifdef BLOCK_PREDICTIVE_INNOVATIONS
    if (frame->innovation_scale > 0.0f && innovation_book_mode(mode)) {
        if (mode >= COARSE_GAIN_INNOVATION_JOINT) {
            const int8_t *row = joint_innovation_book(book, mode) + SHAPE_DIM * frame->second;
            const float scale = joint_innovation_scale(book, mode);
            for (int k = 0; k < SHAPE_DIM; k++)
                expanded[k] = scale * row[k];
        } else {
            const struct shape_factorization factors = innovation_factors(book, frame, mode);
            expand_shape_factors(&factors, frame->second, expanded);
        }
        values = expanded;
    }
#endif
#ifdef BLOCK_FACTORED_SHAPE
    if (factored_shape_active(frame, mode)) {
        expand_factored_shape(book, frame, mode, expanded);
        values = expanded;
    }
#endif
#ifdef BLOCK_PROJECTED_SHAPE
    const int rank = projected_rank(mode, frame->voiced);
    if (rank) {
        expand_projected_shape(frame, mode, rank, expanded);
        values = expanded;
    }
#endif
#if !defined(BLOCK_FACTORED_SHAPE) && !defined(BLOCK_PROJECTED_SHAPE)
    (void)mode;
#endif
#if !defined(BLOCK_FACTORED_SHAPE) && !defined(BLOCK_PROJECTED_SHAPE) && !defined(BLOCK_PACKET_PREDICTION)
    (void)expanded;
#endif
    if (mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED) {
        const int16_t *row = learned_fine_books[learned_fine_bank(frame)] + SHAPE_DIM * frame->second;
        for (int k = 0; k < SHAPE_DIM; k++)
            expanded[k] = (float)row[k] * (1.0f / 256.0f);
        values = expanded;
    }
    if (!values)
        values = book->cb + SHAPE_DIM * frame->second;
#ifdef BLOCK_PACKET_PREDICTION
    if (frame->innovation_scale > 0.0f) {
        for (int k = 0; k < SHAPE_DIM; k++)
            expanded[k] = values[k] * frame->innovation_scale + frame->spectrum_prediction[k];
        return expanded;
    }
#endif
    return values;
}

static void choose_two_stages(struct frame *frame, enum Allocation mode, float weights[SHAPE_DIM],
                              struct MBEST *first, struct MBEST *second,
                              const uint16_t *candidates, int candidate_count)
{
#ifdef BLOCK_VOICED_SPECTRAL_REFIT
    float refit_weights[SHAPE_DIM];
    if (mode == COARSE_GAIN_PROJECTED_VOICED_REFIT && frame->voiced) {
        for (int k = 0; k < SHAPE_DIM; k++)
            refit_weights[k] = weights[k] * voiced_refit_anchor_weights[k / GRID];
        weights = refit_weights;
    }
#endif
    const struct spectral_codebook *books = shape_books(frame, mode);
    for (int i = 0; i < first->entries; i++)
        first->list[i].error = INFINITY;
    second->list[0].error = INFINITY;
    float residual[SHAPE_DIM];
    int indexes[MBEST_STAGES] = {0};
    if (candidates) {
        for (int i = 0; i < candidate_count; i++) {
            indexes[0] = candidates[i];
            float expanded[SHAPE_DIM];
            const float *entry = coarse_codeword(books, indexes[0], expanded);
            float error = 0.0f;
            for (int k = 0; k < SHAPE_DIM; k++) {
                const float delta = (entry[k] - frame->shape[k]) * weights[k];
                error += delta * delta;
            }
            rsvc_spectral_mbest_insert(first, indexes, error);
        }
    } else {
        search_coarse_codebook(books, frame->shape, weights, first, indexes);
    }
    for (int i = 0; i < first->entries && isfinite(first->list[i].error); i++) {
        const int coarse = first->list[i].index[0];
        float expanded[SHAPE_DIM];
        const float *base = coarse_codeword(books, coarse, expanded);
        for (int j = 0; j < SHAPE_DIM; j++)
            residual[j] = frame->shape[j] - base[j];
        indexes[1] = coarse;
#ifdef BLOCK_FACTORED_SHAPE
        if (factored_shape_active(frame, mode)) {
            search_factored_shape(books + 1, frame, mode, residual, weights, second, indexes);
            continue;
        }
#endif
#ifdef BLOCK_PROJECTED_SHAPE
        const int rank = projected_rank(mode, frame->voiced);
        if (rank) {
            search_projected_shape(books + 1, frame, mode, rank, residual, weights, second, indexes);
            continue;
        }
#endif
#ifdef BLOCK_COMPACT_COARSE
        search_fine_codebook(books + 1, residual, weights, second, indexes);
#else
        rsvc_spectral_search_weighted(books[1].cb, residual, weights, SHAPE_DIM, books[1].m, second, indexes);
#endif
    }
    frame->first = second->list[0].index[1];
    frame->second = second->list[0].index[0];
    frame->base_error = second->list[0].error;
}

static void first_two_stages(struct frame *frame, enum Allocation mode, float weights[SHAPE_DIM],
                             struct MBEST *first, struct MBEST *second)
{
    choose_two_stages(frame, mode, weights, first, second, NULL, 0);
}

static int quarter_book_mode(enum Allocation mode)
{
    return mode == COARSE_QUARTER_BOOK || mode == COARSE_QUARTER_WIDE;
}

static int quarter_mode(enum Allocation mode)
{
    return mode == COARSE_QUARTER_TIME || mode == COARSE_QUARTER_SPECTRUM ||
           mode == COARSE_QUARTER_RETIME || quarter_book_mode(mode);
}

static int trajectory_mode(enum Allocation mode)
{
    return mode == COARSE_TRAJECTORY_FIT || mode == COARSE_TRAJECTORY_ATTACK || mode == COARSE_TRAJECTORY_LEVEL;
}

static int excitation_hint_mode(enum Allocation mode)
{
    return mode == COARSE_EXCITATION_LEVEL || mode == COARSE_EXCITATION_HALVES;
}

static int packet_shape_mode(enum Allocation mode)
{
    return mode == COARSE_PACKET_SHAPE || mode == COARSE_PACKET_SLOPES;
}

static int voicing_search_mode(enum Allocation mode)
{
    return mode == COARSE_VOICING_SEARCH || mode == COARSE_VOICING_RELEASE;
}

static int refit_prefix_mode(enum Allocation mode)
{
    return mode == COARSE_PREFIX_REFIT || mode == COARSE_PREFIX_CONTEXT;
}

static int voicing_cue_mode(enum Allocation mode)
{
    return mode == COARSE_VOICING_GAP || mode == COARSE_VOICING_DELAY;
}

static int blended_noise_reduction(enum Allocation mode)
{
    return mode == COARSE_GAIN_NPP_SOFT || mode == COARSE_GAIN_NPP_CONSONANTS;
}

static int joint_tail_mode(enum Allocation mode)
{
    return mode == COARSE_GAIN_JOINT_TAIL || mode == COARSE_GAIN_JOINT_PROFILE;
}

static int gain_matrix_mode(enum Allocation mode)
{
    return mode == COARSE_GAIN_MATRIX || mode == COARSE_GAIN_MATRIX_ANCHORS;
}

enum { SUBFRAME_BANDS = 6, SUBFRAME_DIM = SHAPE_DIM + 2 + 2 * SUBFRAME_BANDS };

static int subframe_refinement(enum Allocation mode)
{
    return mode == COARSE_GAIN_SUBFRAME_SOFT || mode == COARSE_GAIN_SUBFRAME_WIDE ||
           mode == COARSE_GAIN_SUBFRAME_LATE;
}

static int spectral_motion_refinement(enum Allocation mode)
{
    return mode == COARSE_GAIN_SPECTRAL_MOTION || mode == COARSE_GAIN_SPECTRAL_PRIORITY;
}

static int shape_prefix_mode(enum Allocation mode)
{
    return mode >= COARSE_GAIN_SHAPE_PREFIX_GLOBAL && mode <= COARSE_GAIN_SHAPE_PREFIX_RD_FINE;
}

static int timing_mode(enum Allocation mode)
{
    return mode >= COARSE_GAIN_TIMING_MIDDLE && mode <= COARSE_GAIN_TIMING_JOINT;
}

static int spectrum_estimator_mode(enum Allocation mode)
{
    return mode >= COARSE_GAIN_SPECTRUM_BOUNDED && mode <= COARSE_GAIN_SPECTRUM_NOISE_POWER;
}

static int factored_shape_mode(enum Allocation mode)
{
    return (mode >= COARSE_GAIN_FACTOR_TIME && mode <= COARSE_GAIN_FACTOR_UNVOICED_HIGH) ||
           mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_UV || mode == COARSE_GAIN_PACKET_PREDICT_FACTOR_FITTED_UV;
}

static int projected_shape_mode(enum Allocation mode)
{
    return mode >= COARSE_GAIN_PROJECTED_VOICED && mode <= COARSE_GAIN_PROJECTED_WIDE;
}

#ifdef BLOCK_NEIGHBOR_ENABLED
static int voiced_refinement_priority(enum Allocation mode)
{
    return mode == COARSE_GAIN_PROJECTED_VOICED_PRIORITY || mode == COARSE_GAIN_PROJECTED_VOICED_SHAPE;
}
#endif

static int packet_spectrum_prediction(enum Allocation mode)
{
#ifdef BLOCK_PREDICTIVE_INNOVATIONS
    if (innovation_book_mode(mode))
        return 1;
#endif
    return mode >= COARSE_GAIN_PACKET_PREDICT_VOICED && mode <= COARSE_GAIN_PACKET_PREDICT_FACTOR_FITTED_UV;
}

static int decoded_shape_search(enum Allocation mode)
{
    return mode >= COARSE_GAIN_DECODED_ANCHORS && mode <= COARSE_GAIN_DECODED_LOW_COST;
}

static int voiced_index_search(enum Allocation mode)
{
    return mode >= COARSE_GAIN_PROJECTED_SEARCH_FINE && mode <= COARSE_GAIN_PROJECTED_SEARCH_CONTRAST;
}

static int motion_refinement(enum Allocation mode)
{
    return mode == COARSE_GAIN_JOINT_VECTOR_MOTION || subframe_refinement(mode) || spectral_motion_refinement(mode) ||
           mode == COARSE_GAIN_SHORT_UV || mode == COARSE_GAIN_ATTACK_SHAPE ||
           mode == COARSE_GAIN_SUBFRAME_PREDICT_TRACE || mode == COARSE_GAIN_SHAPE_INDEX_TRACE ||
           shape_prefix_mode(mode) || timing_mode(mode) || spectrum_estimator_mode(mode) ||
           factored_shape_mode(mode) || projected_shape_mode(mode) || packet_spectrum_prediction(mode) ||
           decoded_shape_search(mode) ||
           mode == COARSE_GAIN_NPP_BYPASS || mode == COARSE_GAIN_NPP_NOISE_FLOOR;
}

static int joint_vector_mode(enum Allocation mode)
{
    return mode == COARSE_GAIN_JOINT_VECTOR || motion_refinement(mode);
}

static int pitch_triplet_mode(enum Allocation mode)
{
    return mode == COARSE_GAIN_PITCH_TRIPLET || mode == COARSE_GAIN_PITCH_TRIPLET_NEAR ||
           mode == COARSE_GAIN_PITCH_TRIPLET_MIXED;
}

#ifdef BLOCK_JOINT_VECTORS
#include "block_joint_vectors.h"
#ifdef BLOCK_VOICED_SHAPE_REFINEMENT
#include "block_voiced_shape_refinements.h"
#endif
#ifdef BLOCK_FACTORED_REFIT
#include "block_factored_refinements.h"
#endif
#ifdef BLOCK_SUBFRAME_REFINEMENT
#include "block_subframe_books.h"
#endif
#ifdef BLOCK_SPECTRAL_MOTION_REFINEMENT
#include "block_spectral_motion_books.h"
#endif
#ifdef BLOCK_SUBFRAME_PREDICTOR
#include "block_subframe_predictor.h"
#endif

static const float *joint_vector_book(const struct frame *frame, enum Allocation mode, int width)
{
#ifdef BLOCK_VOICED_SHAPE_REFINEMENT
    if (mode == COARSE_GAIN_PROJECTED_VOICED_SHAPE && frame->voiced)
        return voiced_shape_refinements[frame->refinement_group - 1][width];
#endif
    if (motion_refinement(mode)) {
        const int bank = 2 * frame->voiced + (frame->refinement_group - 1);
#ifdef BLOCK_FACTORED_REFIT
        if (mode >= COARSE_GAIN_FACTOR_TIME_REFIT && mode <= COARSE_GAIN_FACTOR_BANDS_REFIT)
            return factored_joint_vectors[mode - COARSE_GAIN_FACTOR_TIME_REFIT][bank][width];
#endif
#ifdef BLOCK_SPECTRAL_MOTION_REFINEMENT
        if (spectral_motion_refinement(mode))
            return spectral_motion_vectors[bank][width];
#endif
#ifdef BLOCK_SUBFRAME_REFINEMENT
        if (subframe_refinement(mode)) {
            const int family = mode == COARSE_GAIN_SUBFRAME_SOFT ? 0 : mode == COARSE_GAIN_SUBFRAME_WIDE ? 1 : 2;
            return subframe_vectors[family][bank][width];
        }
#endif
        return joint_motion_vectors[bank][width];
    }
    return joint_vectors[frame->voiced][width];
}

static int joint_vector_dimensions(enum Allocation mode)
{
    return subframe_refinement(mode) ? SUBFRAME_DIM : SHAPE_DIM + 2;
}
#endif

#ifdef BLOCK_GAIN_MATRIX
#include "block_gain_matrix.h"

static const float (*matrix_gain_book(enum Allocation mode, int voiced))[4]
{
    return mode == COARSE_GAIN_MATRIX ? block_gain_matrix[voiced] : block_gain_matrix_anchors[voiced];
}
#endif

static int gain_search_mode(enum Allocation mode)
{
    return mode == COARSE_GAIN_SEARCH || mode == COARSE_GAIN_SEARCH_RATE || mode == COARSE_GAIN_SEARCH_COMPACT ||
           mode == COARSE_DETAIL_UNVOICED || mode == COARSE_DETAIL_MOTION || excitation_hint_mode(mode) ||
           packet_shape_mode(mode) || quarter_book_mode(mode) || voicing_search_mode(mode) ||
           refit_prefix_mode(mode) || voicing_cue_mode(mode) || mode == COARSE_QUARTER_RETIME ||
           mode == COARSE_GAIN_VOICING_BANDS || mode == COARSE_GAIN_SALIENCE_BANDS ||
           mode == COARSE_GAIN_BAND_ENERGY || blended_noise_reduction(mode) ||
           joint_tail_mode(mode) || gain_matrix_mode(mode) || mode == COARSE_GAIN_QUARTER_PREDICTION ||
           joint_vector_mode(mode) || pitch_triplet_mode(mode);
}

static int conditioned_fine_mode(enum Allocation mode)
{
    return mode == COARSE_FINE_PITCH || mode == COARSE_FINE_CONTEXT;
}

static int spectral_rerank_mode(enum Allocation mode)
{
    return mode == COARSE_SPECTRAL_RERANK || mode == COARSE_SPECTRAL_TRAJECTORY;
}

static int pitch_search_mode(enum Allocation mode)
{
    return mode == COARSE_PITCH_SEARCH || mode == COARSE_PITCH_SEARCH_RATE;
}

static int gain_refinement_search_mode(enum Allocation mode)
{
    return mode == COARSE_GAIN_REFINEMENT_SEARCH || mode == COARSE_GAIN_REFINEMENT_JOINT;
}

static int fitted_gain_mode(enum Allocation mode)
{
    return mode == COARSE_TRAJECTORY_LEVEL || gain_search_mode(mode) || spectral_rerank_mode(mode) ||
           pitch_search_mode(mode) || gain_refinement_search_mode(mode) || conditioned_fine_mode(mode);
}

static int quantize_gain(const struct frame *frame)
{
    float best = INFINITY;
    int index = 0;
    for (int i = 0; i < 32; i++) {
        const float *gain = gain_trajectory32[frame->voiced][i];
        const float middle = gain[0] - frame->level[0], end = 1.25f * (gain[1] - frame->level[1]);
        const float error = middle * middle + end * end;
        if (error < best) {
            best = error;
            index = i;
        }
    }
    return index;
}

static void blend_noise_floor(rsvc_spectral_core *c2, short pcm[FRAME_SAMPLES])
{
    short original[RSVC1200_NPP_SAMPLES];
    rsvc1200_npp *state = &c2->noise_preprocessor;
    for (int offset = 0; offset < FRAME_SAMPLES; offset += RSVC1200_NPP_SAMPLES) {
        short *block = pcm + offset;
        memcpy(original, block, sizeof original);
        rsvc1200_npp_process(state, block);
        if (!state->blocks)
            continue;
        uint64_t energy = 0;
        for (int band = 1; band < RSVC1200_NPP_BANDS; band++) {
            uint64_t floor = state->minimum[band];
            for (unsigned i = 0; i < state->blocks; i++)
                if (state->history[i][band] < floor)
                    floor = state->history[i][band];
            energy += floor;
        }
        /* Noise energies use six fractional bits per sample in the preprocessor. */
        const float rms = sqrtf((float)energy) / 64.0f;
        const float amount = limit_spectrum((rms - 45.0f) / 128.0f, 0.0f, 1.0f);
        for (int i = 0; i < RSVC1200_NPP_SAMPLES; i++)
            block[i] = (short)(original[i] + lroundf(amount * (block[i] - original[i])));
    }
}

static void preprocess(rsvc_spectral_core *c2, short pcm[FRAME_SAMPLES], enum Allocation mode)
{
    if (mode == COARSE_GAIN_NPP_BYPASS)
        return;
    if (mode == COARSE_GAIN_NPP_NOISE_FLOOR) {
        blend_noise_floor(c2, pcm);
        return;
    }
    short original[FRAME_SAMPLES];
    const int blend = blended_noise_reduction(mode);
    if (blend)
        memcpy(original, pcm, sizeof original);
    for (int offset = 0; offset < FRAME_SAMPLES; offset += RSVC1200_NPP_SAMPLES)
        rsvc1200_npp_process(&c2->noise_preprocessor, pcm + offset);
    if (!blend)
        return;
    if (mode == COARSE_GAIN_NPP_SOFT) {
        for (int i = 0; i < FRAME_SAMPLES; i++)
            pcm[i] = (original[i] + pcm[i]) / 2;
    } else {
        int low = original[0] - pcm[0];
        for (int i = 0; i < FRAME_SAMPLES; i++) {
            const int removed = original[i] - pcm[i];
            low += (removed - low) / 2;
            const int sample = pcm[i] + removed - low;
            pcm[i] = sample > SHRT_MAX ? SHRT_MAX : sample < SHRT_MIN ? SHRT_MIN : sample;
        }
    }
}

static float attack_shape_amount(const rsvc_spectral_core *c2, int voiced)
{
    const int16_t *center = c2->pitch_tracker->speech + c2->m_pitch / 2;
    float high[3] = {1.0f, 1.0f, 1.0f}, full = 1.0f;
    for (int n = -72; n < 72; n++) {
        const float difference = center[n] - center[n - 1];
        high[(n + 72) / 48] += difference * difference;
        full += center[n] * center[n];
    }
    const float change = fmaxf(fabsf(high[1] - high[0]) / (high[1] + high[0]),
                               fabsf(high[2] - high[1]) / (high[2] + high[1]));
    const float high_fraction = (high[0] + high[1] + high[2]) / full;
    if (high_fraction < (voiced ? 0.75f : 0.14f))
        return 0.0f;
    return fminf(0.85f, fmaxf(0.0f, (change - 0.30f) * 1.35f));
}

static void blend_consonant_shape(rsvc_spectral_core *c2, float spectrum[GRID], float amount)
{
    if (amount <= 0.0f)
        return;
    float short_shape[GRID], shift = 0.0f;
    const float *frequencies = c2->rate_K_sample_freqs_kHz;
    analyse_short_unvoiced(&c2->c2const, c2->fft_fwd_cfg, c2->pitch_tracker->speech, frequencies, 96, short_shape);
    for (int k = 0; k < GRID; k++)
        shift += spectrum[k] - short_shape[k];
    shift /= GRID;
    for (int k = 0; k < GRID; k++) {
        const float band = fminf(1.0f, fmaxf(0.0f, (frequencies[k] - 0.85f) / 1.6f));
        spectrum[k] += amount * band * (short_shape[k] + shift - spectrum[k]);
    }
}

static void observe_spectrum(rsvc_spectral_core *c2, MODEL *model, float spectrum[GRID], enum Allocation mode)
{
    float *const frequencies = c2->rate_K_sample_freqs_kHz;
    if (!spectrum_estimator_mode(mode)) {
        rsvc_spectral_resample_const_rate_f(&c2->c2const, model, spectrum, frequencies, GRID);
        return;
    }

    const float spacing = model->Wo * c2->c2const.Fs / (1000.0f * TWO_PI);
    const int high_pitch = mode == COARSE_GAIN_SPECTRUM_HIGH_PITCH;
    const int smooth_noise = mode == COARSE_GAIN_SPECTRUM_NOISE_POWER;
    const int bounded = mode == COARSE_GAIN_SPECTRUM_BOUNDED;
    const float blend = high_pitch ? limit_spectrum((spacing - 0.135f) / 0.080f, 0.0f, 1.0f) : 1.0f;
    if (bounded || high_pitch || (smooth_noise && model->voiced))
        rsvc_spectral_resample_const_rate_f(&c2->c2const, model, spectrum, frequencies, GRID);
    if ((high_pitch && (!model->voiced || blend == 0.0f)) || (smooth_noise && model->voiced))
        return;

    float db[MAX_AMP + 1];
    float peak = -100.0f;
    for (int h = 1; h <= model->L; h++) {
        const float center = model->A[h];
        float amplitude = center;
        if (smooth_noise && h > 1 && h < model->L) {
            const float left = model->A[h - 1], right = model->A[h + 1];
            amplitude = sqrtf(0.60f * center * center + 0.20f * (left * left + right * right));
        }
        db[h] = 20.0f * log10f(amplitude + 1e-16f);
        peak = fmaxf(peak, db[h]);
    }
    for (int h = 1; h <= model->L; h++)
        db[h] = fmaxf(peak - 50.0f, db[h]);

    float slope[MAX_AMP + 1];
    if (!bounded) {
        slope[1] = db[2] - db[1];
        slope[model->L] = db[model->L] - db[model->L - 1];
        for (int h = 2; h < model->L; h++)
            slope[h] = monotone_slope(db[h] - db[h - 1], db[h + 1] - db[h]);
    }
    for (int k = 0; k < GRID; k++) {
        const float bin = limit_spectrum(frequencies[k] / spacing, 1.0f, (float)model->L);
        const int left = fminf(model->L - 1, floorf(bin));
        const float first = db[left], second = db[left + 1];
        if (bounded) {
            spectrum[k] = limit_spectrum(spectrum[k], fminf(first, second), fmaxf(first, second));
        } else {
            const float t = bin - left;
            const float difference = second - first;
            const float cubic = first + t * (slope[left] + t * (3.0f * difference - 2.0f * slope[left] -
                slope[left + 1] + t * (slope[left] + slope[left + 1] - 2.0f * difference)));
            if (high_pitch)
                spectrum[k] += blend * (cubic - spectrum[k]);
            else
                spectrum[k] = cubic;
        }
    }
}

static void observe(rsvc_spectral_core *c2, short pcm[FRAME_SAMPLES], struct frame *frame, enum Allocation mode)
{
    preprocess(c2, pcm, mode);
    MODEL model;
    for (int i = 0; i < HOPS; i++) {
        rsvc_analyze_spectral_10ms(c2, &model, pcm + i * c2->n_samp);
        frame->observed_voicing |= (unsigned)(model.voiced != 0) << i;
        if (i == 1 && model.voiced)
            frame->observed_mid_pitch = model.Wo;
#ifdef BLOCK_MIXED_EXCITATION
        if (model.voiced && excitation_hint_mode(mode))
            frame->highband_period[i] = highband_periodicity(c2->pitch_tracker->speech, c2->m_pitch / 2 + 60, model.Wo);
#endif
        const int need_shape = (i & 1) || quarter_mode(mode) || subframe_refinement(mode) ||
                               mode == COARSE_GAIN_SUBFRAME_PREDICT_TRACE ||
                               mode == COARSE_TRAJECTORY_FIT || mode == COARSE_TRAJECTORY_ATTACK ||
                               mode == COARSE_SPECTRAL_TRAJECTORY || packet_shape_mode(mode) ||
                               decoded_shape_search(mode) || voiced_index_search(mode);
        if ((pitch_search_mode(mode) || voicing_search_mode(mode)) && model.voiced) {
            const C2CONST *constants = &c2->c2const;
            const float scale = 32.0f / logf(constants->Wo_max / constants->Wo_min);
            frame->pitch_observations[i] = scale * logf(model.Wo / constants->Wo_min) - 0.5f;
        }
        if (need_shape || fitted_gain_mode(mode)) {
            const int half = i / 2;
            if (need_shape) {
                float spectrum[GRID];
                float *shape = (i & 1) ? frame->shape + half * GRID : frame->quarter[half];
                observe_spectrum(c2, &model, spectrum, mode);
                if (mode == COARSE_GAIN_SHORT_UV && !model.voiced)
                    blend_consonant_shape(c2, spectrum, 0.55f);
                else if (mode == COARSE_GAIN_ATTACK_SHAPE)
                    blend_consonant_shape(c2, spectrum, attack_shape_amount(c2, model.voiced));
                newamp1_remove_shape_level(spectrum, shape, GRID);
                if (i == 1)
                    for (int k = 0; k < GRID; k++)
                        shape[k] *= 0.8f;
            }
            float coarse[NEWAMP1_K], level_shape[NEWAMP1_K];
            rsvc_spectral_resample_const_rate_f(&c2->c2const, &model, coarse, c2->level_freqs_kHz, NEWAMP1_K);
            const float level = fmaxf(-12.0f, newamp1_remove_shape_level(coarse, level_shape, NEWAMP1_K));
            if (i & 1)
                frame->level[half] = level;
            else
                frame->quarter_level[half] = level;
        }
    }
    frame->voiced = model.voiced != 0;
    if (frame->voiced) {
        frame->observed_end_pitch = model.Wo;
        const C2CONST *c = &c2->c2const;
        const float pitch_position = 32 * logf(model.Wo / c->Wo_min) / logf(c->Wo_max / c->Wo_min);
        frame->pitch = (int)fmaxf(0.0f, fminf(31.0f, floorf(pitch_position)));
        const int fine = (int)limit_spectrum(floorf(2.0f * pitch_position), 0, 63);
        frame->pitch_detail = (fine & 1) + 1;
    }
    frame->gain = quantize_gain(frame);
}

static int read_field(const unsigned char bits[BLOCK_BYTES], unsigned *position, int width)
{
    if (*position + width > BLOCK_BITS)
        return -1;
    if (width == 0)
        return 0;
    return (int)rsvc_unpack_binary(bits, position, width);
}

static int base_shape_width(const struct frame frames[FRAMES], enum Allocation mode)
{
    int result = 0;
    for (int i = 0; i < FRAMES; i++) {
        if (skips_spectrum(frames + i))
            continue;
        const struct spectral_codebook *books = shape_books(frames + i, mode);
        result += books[0].log2m + books[1].log2m;
    }
    return result;
}

static void distribute_refinements(const int priority[FRAMES], int count, int widths[FRAMES])
{
    memset(widths, 0, FRAMES * sizeof *widths);
    for (int i = 0; i < count; i++) {
        int best = -1;
        for (int j = 0; j < FRAMES; j++) {
            if (widths[j] == MAX_REFINEMENT)
                continue;
            if (best < 0 || priority[j] * (widths[best] + 1) > priority[best] * (widths[j] + 1))
                best = j;
        }
        assert(best >= 0);
        widths[best]++;
    }
}

static void allocate_refinements(const struct frame frames[FRAMES], enum Allocation mode, int count,
                                 int focus, int widths[FRAMES])
{
    int priority[FRAMES];
    for (int i = 0; i < FRAMES; i++) {
        const int *gain = block_gain_db10[frames[i].voiced][frames[i].gain];
        priority[i] = 100;
        if (mode != EVEN_SHAPE) {
            priority[i] += abs(gain[1] - gain[0]);
            if (i) {
                const struct frame *previous = frames + i - 1;
                const int end = block_gain_db10[previous->voiced][previous->gain][1];
                priority[i] += abs(gain[0] - end) / 2 + 45 * (previous->voiced != frames[i].voiced);
            }
        }
        if (i == focus)
            priority[i] *= 3;
    }
    distribute_refinements(priority, count, widths);
}

static int gain_refinement(enum Allocation mode)
{
    return mode == TRANSIENT_GAIN || mode == HYBRID_GAIN;
}

static const float *shape_refinement_book(const struct frame *frame, int width)
{
#ifdef BLOCK_TRAINED_REFINEMENT
    if (frame->full_shape && frame->refinement_group)
        return block_actual_shape_refinements[frame->voiced][frame->refinement_group - 1][width];
#endif
    return frame->full_shape ? block_full_shape_refinements[frame->voiced][width]
                             : block_shape_refinements[frame->voiced][width];
}

static void choose_shape_rates(struct frame frames[FRAMES], enum Allocation mode, int compressed)
{
    if (mode < HYBRID_SHAPE)
        return;
    int quietest = 0, quietest_cost = INT_MAX;
    for (int i = 0; i < FRAMES; i++) {
        frames[i].full_shape = 1;
        const int *gain = block_gain_db10[frames[i].voiced][frames[i].gain];
        int cost = gain[0] + gain[1] + 2 * abs(gain[0] - gain[1]);
        if (i && frames[i - 1].voiced != frames[i].voiced)
            cost += 45;
        if (cost < quietest_cost) {
            quietest = i;
            quietest_cost = cost;
        }
    }
    if (!compressed)
        frames[quietest].full_shape = 0;
}

static int select_refinement(const struct frame *frame, enum Allocation mode, int width, float weights[])
{
    if (!width)
        return 0;
    if (gain_refinement(mode)) {
        const float *gain = gain_trajectory32[frame->voiced][frame->gain];
        float residual[2] = {frame->level[0] - gain[0], frame->level[1] - gain[1]};
        float weighting[2] = {1.0f, 1.25f};
        return nearest(block_gain_refinements[frame->voiced][width], 1 << width, residual, weighting, 2);
    }
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM], fine_expanded[SHAPE_DIM];
    const float *coarse = coarse_codeword(books, frame->first, expanded);
    const float *fine = fine_codeword(books + 1, frame, mode, fine_expanded);
    float residual[SHAPE_DIM];
    for (int i = 0; i < SHAPE_DIM; i++)
        residual[i] = frame->shape[i] - (coarse[i] + fine[i]);
    return nearest(shape_refinement_book(frame, width), 1 << width, residual, weights, SHAPE_DIM);
}

#include "block_synthesis.h"

static void decode_anchors(rsvc_spectral_core *c2, const struct frame *frame, int shape_width,
                           int gain_width, enum Allocation mode, int post_filter,
                           float anchors[2][GRID], float levels[2])
{
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM], fine_expanded[SHAPE_DIM];
    const float *coarse = coarse_codeword(books, frame->first, expanded);
    const float *fine = fine_codeword(books + 1, frame, mode, fine_expanded);
    const float *gain = gain_trajectory32[frame->voiced][frame->gain];
    const float *shift = NULL, *level_shift = NULL, *joint_gain = NULL, *extra_shape = NULL;
    if (gain_width) {
        if (has_secondary_spectrum(frame))
            extra_shape = shape_refinement_book(frame, gain_width) + SHAPE_DIM * frame->gain_extra;
        else
            level_shift = block_gain_refinements[frame->voiced][gain_width] + 2 * frame->gain_extra;
    }
    if (shape_width) {
#ifdef BLOCK_JOINT_VECTORS
        if (joint_vector_mode(mode)) {
            joint_gain = joint_vector_book(frame, mode, shape_width) + joint_vector_dimensions(mode) * frame->refinement;
            shift = joint_gain + 2;
        } else
#endif
            shift = shape_refinement_book(frame, shape_width) + SHAPE_DIM * frame->refinement;
    }
    const float contrast = 1.30f;
    for (int i = 0; i < 2; i++) {
        for (int k = 0; k < GRID; k++) {
            const int j = GRID * i + k;
            float shape = coarse[j] + fine[j];
            if (shift)
                shape += shift[j];
            if (extra_shape)
                shape += 0.72f * extra_shape[j];
            anchors[i][k] = shape * (i ? 1.0f : 1.25f);
        }
        if (post_filter)
            rsvc_spectral_post_filter_newamp1(anchors[i], c2->rate_K_sample_freqs_kHz, GRID, contrast);
        float base = gain[i];
#ifdef BLOCK_GAIN_MATRIX
        if (gain_matrix_mode(mode))
            base = matrix_gain_book(mode, frame->voiced)[frame->gain][2 * i + 1];
#endif
        levels[i] = base + (level_shift ? level_shift[i] : 0.0f);
        if (joint_gain)
            levels[i] += joint_gain[i];
        for (int k = 0; k < GRID; k++)
            anchors[i][k] += levels[i];
    }
}

#ifdef BLOCK_PREFIX_ENABLED
#include "block_prefix.h"
#ifdef BLOCK_NEIGHBOR_ENABLED
#include "block_neighbors.h"
#endif
#endif

enum ExactField {
    EXACT_NONE, EXACT_PITCH, EXACT_GAIN, EXACT_VOICED_SPECTRUM, EXACT_UNVOICED_SPECTRUM,
    EXACT_VOICED_MIDPOINT, EXACT_VOICED_ENDPOINT
};

struct exact_fields {
    float pitch;
    float level[2];
    float shape[2][GRID];
};

#include "voicing_transition_timing.h"
static void transition_features(float values[12], const float left[GRID],
                                const float middle[GRID], const float right[GRID],
                                const float levels[2], float last_gain)
{
    values[0] = levels[0] - last_gain;
    values[1] = levels[1] - levels[0];
    values[2] = levels[0];
    for (unsigned i = 0; i < 3; ++i) {
        float a = 0.0f, b = 0.0f, c = 0.0f;
        const unsigned first = i == 0 ? 0 : i == 1 ? 7 : 17;
        const unsigned last = i == 0 ? 7 : i == 1 ? 17 : GRID;
        for (unsigned k = first; k < last; ++k) {
            a += left[k];
            b += middle[k];
            c += right[k];
        }
        const float inverse = 1.0f / (last - first);
        a = a * inverse - last_gain;
        b = b * inverse - levels[0];
        c = c * inverse - levels[1];
        values[3 + i] = b;
        values[6 + i] = b - a;
        values[9 + i] = c - b;
    }
}


static void waveform_level_features(float feature[8], const float *spectrum,
                                    const float levels[2], float previous, int hop)
{
    const float left = hop < 2 ? previous : levels[0];
    const float level = hop & 1 ? .5f * (left + levels[hop / 2]) : left;
    feature[0] = 1.0f;
    feature[1] = limit_spectrum((levels[0] - previous) / 15.0f, -2.0f, 2.0f);
    feature[2] = limit_spectrum((levels[1] - levels[0]) / 15.0f, -2.0f, 2.0f);
    feature[3] = limit_spectrum((level - 12.0f) / 15.0f, -2.0f, 2.0f);
    feature[4] = limit_spectrum((spectrum[7] - spectrum[15]) / 20.0f, -2.0f, 2.0f);
    feature[5] = limit_spectrum((spectrum[15] - spectrum[24]) / 20.0f, -2.0f, 2.0f);
    feature[6] = limit_spectrum((spectrum[3] - level) / 20.0f, -2.0f, 2.0f);
    feature[7] = limit_spectrum((spectrum[24] - level) / 20.0f, -2.0f, 2.0f);
}

static const float waveform_correction[8][8] = {
    {1.584201f, 0.513369f, 0.247690f, -1.040061f, 0.506404f, 1.013953f, 0.215833f, 1.404899f},
    {1.235054f, 0.658820f, -0.002191f, -0.487992f, 0.198403f, 0.378335f, -0.366019f, 0.731912f},
    {1.159866f, 0.198873f, 0.532706f, -0.733289f, 0.366250f, 0.748342f, 0.232443f, 1.099528f},
    {0.938252f, 0.385215f, 0.365268f, -0.431707f, 0.028661f, 0.136246f, -0.243031f, 0.254818f},
    {1.318218f, 0.372445f, 0.517796f, -0.804480f, 0.332974f, 0.755989f, 0.131830f, 0.985718f},
    {1.001267f, -0.278303f, 0.923095f, -0.414121f, 0.072213f, 0.200838f, -0.255872f, 0.407310f},
    {1.805152f, -0.515497f, -0.076691f, -1.090478f, 0.592229f, 1.240088f, 0.149137f, 1.724458f},
    {1.183724f, -0.497066f, 0.501480f, -0.476110f, 0.187186f, 0.324947f, -0.376277f, 0.653389f},
};

static const float band_level_coefficients[8][7] = {
    {1.015971f, -1.224504f, -1.108983f, -1.357518f, -1.277967f, -1.179728f, -1.338589f},
    {-0.006558f, -0.023989f, 0.017465f, 0.011835f, -0.012921f, -0.117498f, -0.141613f},
    {0.117502f, -0.330832f, -0.191569f, -0.155326f, -0.179070f, -0.185182f, -0.100284f},
    {-0.084677f, 0.550834f, 0.536278f, 0.508882f, 0.566634f, 0.871777f, 0.804276f},
    {0.460280f, -0.294432f, -0.503144f, 0.087929f, 0.229878f, 0.184111f, 0.143533f},
    {0.361161f, -0.511180f, -0.638117f, -0.305375f, 0.087686f, 0.086633f, -0.006407f},
    {-1.073995f, -0.037215f, 0.764693f, 0.777910f, 0.567212f, 0.340077f, 0.360355f},
    {0.028986f, -0.544013f, -0.515666f, -0.265037f, -0.156552f, -0.021938f, -0.209947f},
};
static const unsigned char band_level_left[GRID] = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5};
static const float band_level_fraction[GRID] = {0.000000f, 0.185435f, 0.382484f, 0.591144f, 0.812102f, 0.033677f, 0.214741f, 0.406477f, 0.609513f, 0.824515f, 0.035398f, 0.198922f, 0.372083f, 0.555450f, 0.749624f, 0.955242f, 0.132617f, 0.309388f, 0.496576f, 0.694797f, 0.904700f, 0.122880f, 0.350662f, 0.591870f, 0.847293f, 0.137251f, 0.471047f, 0.824516f, 1.000000f};

static void synthesise_frame(rsvc_spectral_core *c2, short pcm[FRAME_SAMPLES], const struct frame *frame,
                             const int shape_widths[FRAMES], const int gain_widths[FRAMES], int packet_index,
                             enum Allocation mode,
                             enum SpectrumInterpolation interpolation, struct synthesis_history *history,
                             enum ExactField field, const struct exact_fields *exact)
{
    const int shape_width = shape_widths[packet_index], gain_width = gain_widths[packet_index];
    float anchors[2][GRID], levels[2];
    const int recovery = receiver_profile(interpolation);
    const int adaptive_filter = c2->post_filter_en && interpolation == SPECTRUM_FORMANT_ADAPTIVE;
    decode_anchors(c2, frame, shape_width, gain_width, mode, c2->post_filter_en && !adaptive_filter,
                   anchors, levels);
    if (field == EXACT_GAIN) {
        for (int half = 0; half < 2; half++) {
            const float correction = exact->level[half] - levels[half];
            for (int k = 0; k < GRID; k++)
                anchors[half][k] += correction;
            levels[half] = exact->level[half];
        }
    } else if (frame->voiced ? field == EXACT_VOICED_SPECTRUM || field == EXACT_VOICED_MIDPOINT ||
                              field == EXACT_VOICED_ENDPOINT : field == EXACT_UNVOICED_SPECTRUM) {
        const int first = field == EXACT_VOICED_ENDPOINT;
        const int limit = field == EXACT_VOICED_MIDPOINT ? 1 : 2;
        for (int half = first; half < limit; half++) {
            for (int k = 0; k < GRID; k++)
                anchors[half][k] = exact->shape[half][k] * (half ? 1.0f : 1.25f);
            if (c2->post_filter_en)
                rsvc_spectral_post_filter_newamp1(anchors[half], c2->rate_K_sample_freqs_kHz, GRID, 1.5f);
            for (int k = 0; k < GRID; k++)
                anchors[half][k] += levels[half];
        }
    }
    const int curved = interpolation == SPECTRUM_PHASE_GRID_CURVE;
    const int has_following = curved && packet_index + 1 < FRAMES;
    float following[2][GRID], following_levels[2];
    if (has_following)
        decode_anchors(c2, frame + 1, shape_widths[packet_index + 1], gain_widths[packet_index + 1],
                       mode, c2->post_filter_en, following, following_levels);
    float pitch = frame->voiced ? rsvc_spectral_decode_pitch(&c2->c2const, 2 * frame->pitch + 1, 6)
                                 : TWO_PI / 100.0f;
    if (frame->pitch_detail) {
        const int refined = fine_pitch_index(frame);
        pitch = rsvc_spectral_decode_pitch(&c2->c2const, 2 * refined + 1, 7);
    }
    if (field == EXACT_PITCH && frame->voiced)
        pitch = exact->pitch;
    float wo[HOPS];
    int harmonic_count[HOPS], voiced[HOPS];
    rsvc_spectral_interp_Wo_v(wo, harmonic_count, voiced, c2->Wo_left, pitch, c2->voicing_left, frame->voiced);
    if (c2->voicing_left != frame->voiced) {
        float transition[12];
        transition_features(transition, c2->prev_rate_K_vec_, anchors[0], anchors[1], levels, c2->previous_gain);
        const bool onset = frame->voiced != 0;
        const float p0 = onset ? probability_onset_1(transition) : probability_release_1(transition);
        const float p1 = onset ? probability_onset_2(transition) : probability_release_2(transition);
        const float certainty = 0.800f;
        const bool early = onset ? p0 >= certainty && p1 >= .50f : p0 <= 1.0f - certainty && p1 <= .50f;
        const bool late = onset ? p1 <= 1.0f - certainty : p1 >= certainty;
        if (early || late) {
            const int hop = early ? 1 : 2;
            voiced[hop] = early ? frame->voiced : c2->voicing_left;
            wo[hop] = voiced[hop] ? (onset ? pitch : c2->Wo_left) : TWO_PI / 100.0f;
            harmonic_count[hop] = (int)floorf(PI / wo[hop]);
        }
    }

    /* A large step between voiced anchors is better represented by two stable pitches. */
    if (c2->voicing_left && frame->voiced &&
        (pitch > 1.55f * c2->Wo_left || c2->Wo_left > 1.55f * pitch)) {
        for (int hop = 1; hop < HOPS; hop++) {
            wo[hop] = hop < 2 ? c2->Wo_left : pitch;
            harmonic_count[hop] = (int)floorf(PI / wo[hop]);
        }
    }
    if (frame->voicing_mask) {
        for (int hop = 1; hop < HOPS; hop++) {
            const int decision = ((frame->voicing_mask - 1) >> (hop - 1)) & 1;
            if (voiced[hop] == decision)
                continue;
            voiced[hop] = decision;
            wo[hop] = !decision ? TWO_PI / 100.0f : frame->voiced ? pitch : c2->Wo_left;
            harmonic_count[hop] = (int)floorf(PI / wo[hop]);
        }
    }
    if (frame->unvoiced_hop) {
        const int hop = frame->unvoiced_hop;
        voiced[hop] = 0;
        wo[hop] = TWO_PI / 100.0f;
        harmonic_count[hop] = (int)floorf(PI / wo[hop]);
    }
#ifdef BLOCK_PREFIX_ENABLED
    if (frame->wave_hint && mode == ENTROPY_VOICING) {
        for (int i = 1; i < HOPS; i++) {
            const int use_left = i < frame->wave_hint;
            voiced[i] = use_left ? c2->voicing_left : frame->voiced;
            wo[i] = voiced[i] ? (use_left ? c2->Wo_left : pitch) : TWO_PI / 100.0f;
            harmonic_count[i] = (int)floorf(PI / wo[i]);
        }
    } else if (frame->wave_hint && mode == ENTROPY_MID_PITCH) {
        const float mid = 0.5f * (c2->Wo_left + pitch) * mid_pitch_scales[frame->wave_hint - 1];
        wo[2] = fmaxf(c2->c2const.Wo_min, fminf(mid, c2->c2const.Wo_max));
        wo[1] = 0.5f * (c2->Wo_left + wo[2]);
        wo[3] = 0.5f * (wo[2] + pitch);
        for (int i = 1; i < HOPS; i++)
            harmonic_count[i] = (int)floorf(PI / wo[i]);
    }
#endif
#ifdef BLOCK_INFER_VOICING
    if (c2->voicing_left != frame->voiced) {
        const float gains[] = {c2->previous_gain, levels[0], levels[1]};
        const int boundary = infer_voicing_boundary(c2->prev_rate_K_vec_, anchors[0], anchors[1],
                                                    gains, GRID, 1);
        if (boundary != 2) {
            const int hop = boundary == 1 ? 1 : 2;
            voiced[hop] = hop < boundary ? c2->voicing_left : frame->voiced;
            wo[hop] = voiced[hop] ? (hop < boundary ? c2->Wo_left : pitch) : TWO_PI / 100.0f;
            harmonic_count[hop] = (int)floorf(PI / wo[hop]);
        }
    }
#endif

    for (int i = 0; i < HOPS; i++) {
        float spectrum[GRID];
        const float *left = i < 2 ? c2->prev_rate_K_vec_ : anchors[0];
        const float *right = i < 2 ? anchors[0] : anchors[1];
        if (frame->quarter_gap && mode == COARSE_QUARTER_RETIME && frame->wave_hint) {
            float weights[3];
            retimed_shape_weights(i, frame->wave_hint, weights);
            const float left_gain = i < 2 ? c2->previous_gain : levels[0];
            const float right_gain = levels[i / 2];
            const float step_gain = (i & 1) ? 0.5f * (left_gain + right_gain) : left_gain;
            for (int k = 0; k < GRID; k++) {
                spectrum[k] = step_gain + weights[0] * (c2->prev_rate_K_vec_[k] - c2->previous_gain) +
                              weights[1] * (anchors[0][k] - levels[0]) +
                              weights[2] * (anchors[1][k] - levels[1]);
            }
        } else if ((i & 1) && frame->quarter_gap == i / 2 + 1 && mode != COARSE_QUARTER_RETIME) {
            for (int k = 0; k < GRID; k++) {
                if (quarter_book_mode(mode))
                    spectrum[k] = 0.5f * (left[k] + right[k]) +
                                  quarter_correction(mode, frame->voiced, frame->wave_hint, k);
                else
                    spectrum[k] = quarter_spectrum(left[k], right[k], c2->rate_K_sample_freqs_kHz[k],
                                                    mode, frame->wave_hint);
            }
        } else if (i & 1) {
            spectrum_midpoint(spectrum, left, right, c2->rate_K_sample_freqs_kHz, interpolation,
                              c2->voicing_left && frame->voiced);
            if (interpolation == SPECTRUM_RELEASE) {
                const float left_level = i == 1 ? c2->previous_gain : levels[0];
                const float drop = left_level - levels[i / 2];
                const float correction = fminf(3.0f, 0.25f * fmaxf(0.0f, drop - 5.0f));
                for (int k = 0; k < GRID; k++)
                    spectrum[k] -= correction;
            }
        } else {
            memcpy(spectrum, left, sizeof spectrum);
        }
        if (i & 1) {
            const float left_level = i == 1 ? c2->previous_gain : levels[0];
            const float right_level = levels[i / 2];
            if (curved) {
                for (int k = 0; k < GRID; k++) {
                    const float a = left[k] - left_level, b = right[k] - right_level;
                    const float current = b - a;
                    const float before = i == 1 ? (history->has_middle ? a - (history->middle[k] - history->middle_level) : current)
                                                : a - (c2->prev_rate_K_vec_[k] - c2->previous_gain);
                    const float after = i == 1 ? (anchors[1][k] - levels[1]) - b
                                               : (has_following ? (following[0][k] - following_levels[0]) - b : current);
                    const float delta = 0.125f * (monotone_slope(before, current) - monotone_slope(current, after));
                    spectrum[k] += limit_spectrum(delta, -2.5f, 2.5f);
                }
            } else if (i == 1 && interpolation == SPECTRUM_PHASE_GRID_BOUNDARIES && c2->voicing_left != frame->voiced) {
                for (int k = 0; k < GRID; k++) {
                    const float frequency = c2->rate_K_sample_freqs_kHz[k];
                    const float taper = limit_spectrum((frequency - 0.85f) / 1.8f, 0.0f, 1.0f);
                    const float shape_change = (right[k] - right_level) - (left[k] - left_level);
                    spectrum[k] -= 0.36f * taper * shape_change;
                }
            }
        }
#if defined(BLOCK_SUBFRAME_REFINEMENT) || defined(BLOCK_SUBFRAME_PREDICTOR)
        if (shape_width && (i == 3 || (i == 1 && packet_index))) {
            const float *correction = NULL;
#ifdef BLOCK_SUBFRAME_REFINEMENT
            if (subframe_refinement(mode)) {
                const float *code = joint_vector_book(frame, mode, shape_width) + SUBFRAME_DIM * frame->refinement;
                correction = code + SHAPE_DIM + 2 + (i / 2) * SUBFRAME_BANDS;
            }
#endif
#ifdef BLOCK_SUBFRAME_PREDICTOR
            if (mode == COARSE_GAIN_JOINT_VECTOR_MOTION &&
                (interpolation == SPECTRUM_PHASE_GRID_PREDICT || interpolation == SPECTRUM_PHASE_GRID_PREDICT_SHAPE)) {
                const int bank = 2 * frame->voiced + frame->refinement_group - 1;
                correction = subframe_predictor[bank][shape_width] +
                             SUBFRAME_BANDS * (2 * frame->refinement + i / 2);
            }
#endif
            if (correction)
                add_subframe_correction(spectrum, correction, interpolation == SPECTRUM_PHASE_GRID_PREDICT_SHAPE);
        }
#endif
#ifdef BLOCK_GAIN_MATRIX
        if ((i & 1) && gain_matrix_mode(mode)) {
            const float *row = matrix_gain_book(mode, frame->voiced)[frame->gain];
            const float gain_correction = i == 1
                ? row[0] - 0.5f * (c2->previous_gain + row[1])
                : row[2] - 0.5f * (row[1] + row[3]);
            for (int k = 0; k < GRID; k++)
                spectrum[k] += gain_correction;
        } else if ((i & 1) && (mode == COARSE_GAIN_QUARTER_PREDICTION || interpolation == SPECTRUM_GAIN_QUARTERS)) {
            const float delta = block_gain_quarter_delta[2 * c2->voicing_left + frame->voiced][frame->gain][i / 2];
            for (int k = 0; k < GRID; k++)
                spectrum[k] += delta;
        }
#endif
        if (adaptive_filter) {
            const float left_gain = i < 2 ? c2->previous_gain : levels[0];
            const float gain = (i & 1) ? 0.5f * (left_gain + levels[i / 2]) : left_gain;
            const float strength = limit_spectrum((gain - 5.0f) / 22.0f, 0.0f, 1.0f);
            const float boost = voiced[i] ? 0.55f : 0.20f;
            rsvc_spectral_post_filter_newamp1(spectrum, c2->rate_K_sample_freqs_kHz, GRID, 1.0f + boost * strength);
        }
        const int emphasis = interpolation == SPECTRUM_PHASE_GRID_PRESENCE ||
                             interpolation == SPECTRUM_PHASE_GRID_CONSONANTS;
        if (emphasis) {
            const float left_level = i < 2 ? c2->previous_gain : levels[0];
            const float level = (i & 1) ? 0.5f * (left_level + levels[i / 2]) : left_level;
            emphasise_speech_band(spectrum, c2->rate_K_sample_freqs_kHz, interpolation, voiced[i], level);
        }
        if (frame->level_delta && abs(i - frame->level_hop) <= 1) {
            const float delta = frame->level_delta * (i == frame->level_hop ? 1.0f : 0.20f);
            for (int k = 0; k < GRID; k++)
                spectrum[k] += delta;
        }
        if (recovery)
            recover_transient(spectrum, left, right, c2->rate_K_sample_freqs_kHz, interpolation,
                              i & 1, voiced[i], c2->voicing_left != frame->voiced);
        const float left_level = i < 2 ? c2->previous_gain : levels[0];
        const float level = (i & 1) ? .5f * (left_level + levels[i / 2]) : left_level;
        const float threshold = frame->voiced != c2->voicing_left ? 5.0f : -3.0f;
        const float correction_strength = limit_spectrum((level - threshold) / 14.0f, 0.0f, 1.0f);
        if (voiced[i] && correction_strength > 0.0f) {
            float feature[8], change[7] = {0};
            waveform_level_features(feature, spectrum, levels, c2->previous_gain, i);
            for (int j = 0; j < 8; ++j)
                for (int b = 0; b < 7; ++b)
                    change[b] += feature[j] * band_level_coefficients[j][b];
            for (int b = 0; b < 7; ++b)
                change[b] = correction_strength * limit_spectrum(change[b], -1.65f, 1.65f);
            float peak = spectrum[0];
            for (int k = 1; k < GRID; ++k)
                peak = fmaxf(peak, spectrum[k]);
            float before = 0.0f, after = 0.0f;
            for (int k = 0; k < GRID; ++k) {
                const unsigned b = band_level_left[k];
                const float relative = spectrum[k] - peak;
                const float correction = change[b] + band_level_fraction[k] * (change[b + 1] - change[b]);
                before += POW10F(relative / 10.0f);
                after += POW10F((relative + correction) / 10.0f);
                spectrum[k] += correction;
            }
            const float compensation = 10.000f * log10f(before / after);
            for (int k = 0; k < GRID; ++k)
                spectrum[k] += compensation;
        }
        MODEL model = {.Wo = wo[i], .L = harmonic_count[i], .voiced = voiced[i]};
        COMP phase[MAX_AMP + 1];
        rsvc_spectral_resample_rate_L(&c2->c2const, &model, spectrum, c2->rate_K_sample_freqs_kHz, GRID);
        const float spacing = model.Wo * c2->c2const.Fs / (1000.0f * TWO_PI);
        if (model.voiced && interpolation == SPECTRUM_FORMANT_LOCAL)
            formant_contrast(&model, spacing);
        if (model.voiced && (interpolation == SPECTRUM_HARMONIC_BANDS || interpolation == SPECTRUM_PHASE_GRID_BANDS ||
                             interpolation == SPECTRUM_GRID_PHASE_FRACTIONAL_BANDS))
            integrate_harmonics(&model, spacing, spectrum, c2->rate_K_sample_freqs_kHz);
        if (recovery)
            recover_harmonics(&model, spectrum, spacing, interpolation);
        const int use_grid_phase = interpolation == SPECTRUM_PHASE_GRID || interpolation == SPECTRUM_EXACT_GRID ||
                                   interpolation == SPECTRUM_PHASE_GRID_EDGES || interpolation == SPECTRUM_PHASE_GRID_BANDS ||
                                   interpolation == SPECTRUM_PHASE_GRID_BOUNDARIES || curved ||
                                   interpolation == SPECTRUM_PHASE_GRID_NOISE_EDGES ||
                                   interpolation == SPECTRUM_PHASE_GRID_NOISE_BANDS || emphasis || recovery ||
                                   grid_phase_fractional(interpolation) ||
                                   interpolation == SPECTRUM_PHASE_GRID_PREDICT ||
                                   interpolation == SPECTRUM_PHASE_GRID_PREDICT_SHAPE ||
                                   (interpolation >= SPECTRUM_PHASE_GRID_CONTINUOUS_SHORT &&
                                    interpolation <= SPECTRUM_PHASE_GRID_CONTINUOUS_BALANCED) ||
                                   (interpolation == SPECTRUM_PHASE_GRID_HIGH && spacing >= 0.155f);
        if (model.voiced && use_grid_phase)
            rate_k_phase(c2, phase, &model, spectrum, interpolation, history);
        else
            rsvc_spectral_determine_phase(&c2->c2const, phase, &model, NEWAMP1_PHASE_NFFT,
                            c2->phase_fft_fwd_cfg, c2->phase_fft_inv_cfg);
        adjust_voiced_phase(phase, &model, interpolation, c2->voicing_left != frame->voiced, &history->phase_state);
#ifdef BLOCK_MIXED_EXCITATION
        const int exact = interpolation == SPECTRUM_EXACT_HARMONICS ||
                          interpolation == SPECTRUM_EXACT_GRID || interpolation == SPECTRUM_EXACT_FLOW;
        gain32_set_exact_oscillators(exact);
        if (interpolation == SPECTRUM_EXACT_FLOW && model.voiced && history->previous_wo > 0.0f)
            c2->ex_phase += 0.5f * (history->previous_wo - model.Wo) * c2->n_samp;
        if (excitation_hint_mode(mode))
            gain32_set_mixed_excitation(excitation_fraction(mode, frame->excitation - 1, i), 0, 0);
        else
            set_block_excitation(interpolation, spectrum, c2->rate_K_sample_freqs_kHz,
                                 frame->voiced - c2->voicing_left, i, model.Wo * c2->c2const.Fs / TWO_PI);
#endif
        float synthesis_gain = 1.5f;
        float amplitude_scale = 1.0f;
        if (recovery) {
            const float left_level = i < 2 ? c2->previous_gain : levels[0];
            const float level = (i & 1) ? 0.5f * (left_level + levels[i / 2]) : left_level;
            const float correction = receiver_gain(history, interpolation, level,
                                                   fmaxf(levels[0], levels[1]), model.voiced);
            if (correction > 0.0f)
                synthesis_gain *= POW10F(correction / 20.0f);
        }
        /* Use the average frequency for modest voiced pitch changes. */
        if (model.voiced && history->previous_wo > 0.0f) {
            const float step = history->previous_wo - model.Wo;
            if (fabsf(step) < 0.15f * model.Wo)
                c2->ex_phase += 0.5f * step * c2->n_samp;
        }
        float model_power = 0.0f;
        for (int h = 1; h <= model.L; ++h)
            model_power += model.A[h] * model.A[h];
        if (model_power > 2600000.0f) {
            const float left_level = i < 2 ? c2->previous_gain : levels[0];
            const float level = (i & 1) ? 0.5f * (left_level + levels[i / 2]) : left_level;
            const float limit = (model.voiced ? 3300.0f : 1250.0f) *
                POW10F((level - 0.46f * fmaxf(0.0f, level - 31.0f)) / 10.0f);
            const float allowance = fmaxf(2600000.0f, limit);
            if (model_power > allowance) {
                const float scale = fmaxf(0.55f, powf(allowance / model_power, 0.23f));
                amplitude_scale = scale;
            }
        }
        float x[8];
        waveform_level_features(x, spectrum, levels, c2->previous_gain, i);
        const float *weights = waveform_correction[2 * i + (model.voiced != 0)];
        float offset = 0.0f;
        for (int k = 0; k < 8; ++k)
            offset += weights[k] * x[k];
        offset = limit_spectrum(offset, -1.45f, 1.45f);
        if (offset < 0.0f)
            amplitude_scale *= POW10F(1.000f * offset / 20.0f);
        rsvc_synthesize_spectral_10ms(c2, pcm + i * c2->n_samp, &model, phase, synthesis_gain, amplitude_scale);
        history->previous_wo = model.voiced ? model.Wo : 0.0f;
    }
    if (curved) {
        memcpy(history->middle, anchors[0], sizeof anchors[0]);
        history->middle_level = levels[0];
        history->has_middle = 1;
    }
    memcpy(c2->prev_rate_K_vec_, anchors[1], sizeof anchors[1]);
    c2->Wo_left = pitch;
    c2->voicing_left = frame->voiced;
    c2->previous_gain = levels[1];
}

_Static_assert((int)BLOCK_SAMPLES == (int)RSVC600_SAMPLES &&
               (int)BLOCK_BYTES == (int)RSVC600_BYTES,
               "RSVC 600 packet geometry must match the public format");

static const enum Allocation packet_mode = COARSE_GAIN_PACKET_PREDICT_UNVOICED;

enum { block_search_depth = 16 };

struct rsvc600_encode_context {
    rsvc_spectral_core codec;
    rsvc_pitch_state pitch_tracker;
    struct MBEST first, second;
    struct MBEST_LIST first_list[block_search_depth], second_list[1];
};

struct rsvc600_decode_context {
    rsvc_spectral_core codec;
    struct synthesis_history history;
    int16_t packet_tail[60];
    bool have_packet_tail;
};

bool rsvc600_encoder_init(rsvc600_encoder *state)
{
    state->context = NULL;
    struct rsvc600_encode_context *context = calloc(1, sizeof *context);
    if (!context)
        return false;
    if (!rsvc_spectral_core_init(&context->codec, &context->pitch_tracker)) {
        free(context);
        return false;
    }
    context->first = (struct MBEST){block_search_depth, context->first_list};
    context->second = (struct MBEST){1, context->second_list};
    for (int i = 0; i < context->first.entries; ++i)
        context->first_list[i].error = 1E32;
    context->second_list[0].error = 1E32;
    state->context = context;
    return true;
}

bool rsvc600_decoder_init(rsvc600_decoder *state)
{
    state->context = NULL;
    struct rsvc600_decode_context *context = calloc(1, sizeof *context);
    if (!context)
        return false;
    if (!rsvc_spectral_core_init(&context->codec, NULL)) {
        free(context);
        return false;
    }
    /* Keep upper harmonics from lining up into short pulses. */
    context->codec.periodic_limit = 2600.0f * (TWO_PI / RSVC_SAMPLE_RATE);
    context->codec.limit_negative_peaks = true;
    context->history.phase_state = UINT32_C(0x9e3779b9);
    state->context = context;
    return true;
}

void rsvc600_encoder_destroy(rsvc600_encoder *state)
{
    if (state->context) {
        rsvc_spectral_core_destroy(&state->context->codec);
        free(state->context);
        state->context = NULL;
    }
}

void rsvc600_decoder_destroy(rsvc600_decoder *state)
{
    if (state->context) {
        rsvc_spectral_core_destroy(&state->context->codec);
        free(state->context);
        state->context = NULL;
    }
}

void rsvc600_encode(rsvc600_encoder *state, uint8_t *packet, const int16_t *pcm)
{
    struct rsvc600_encode_context *context = state->context;
    short input[BLOCK_SAMPLES];
    memcpy(input, pcm, sizeof input);
    encode_coarse_block(&context->codec, packet, input, packet_mode,
                        &context->first, &context->second, NULL, 0);
}

static void limit_packet_join(int16_t pcm[BLOCK_SAMPLES],
                              const int16_t before[60], bool have_before)
{
    if (!have_before)
        return;
    const float left = (float)pcm[0] - before[59];
    const float right = (float)pcm[0] - pcm[1];
    const float rebound = fminf(fabsf(left), fabsf(right));
    if (left * right <= 0.0f || rebound < 220.0f || fabsf(left - right) > .60f * rebound)
        return;

    float energy = 0.0f;
    for (unsigned i = 1; i < 60; ++i) {
        const float previous_delta = (float)before[i] - before[i - 1];
        const float current_delta = (float)pcm[i + 1] - pcm[i];
        energy += previous_delta * previous_delta + current_delta * current_delta;
    }
    const float allowed = 4.16f * sqrtf(fmaxf(256.0f, energy / 118.0f));
    if (rebound > allowed)
        pcm[0] = (int16_t)lrintf(pcm[0] - copysignf(rebound - allowed, left));
}

static void soften_isolated_bursts(int16_t pcm[BLOCK_SAMPLES], const struct frame frames[FRAMES])
{
    enum { step = 20, regions = BLOCK_SAMPLES / step, reach = 12 };
    _Static_assert(BLOCK_SAMPLES % step == 0, "Burst guard requires equal regions");
    float energy[regions], gain[regions];
    for (int i = 0; i < regions; ++i) {
        float sum = 0.0f;
        for (int j = 0; j < step; ++j) {
            const float sample = pcm[step * i + j];
            sum += sample * sample;
        }
        energy[i] = sum / step;
        gain[i] = 1.0f;
    }
    bool affected = false;
    for (int i = 4; i + 4 < regions; ++i) {
        if (energy[i] <= 6500.0f * 6500.0f)
            continue;
        float left = 0.0f, right = 0.0f;
        int left_count = 0, right_count = 0;
        for (int distance = 6; distance <= reach; ++distance) {
            if (i - distance >= 0) {
                left += energy[i - distance];
                ++left_count;
            }
            if (i + distance < regions) {
                right += energy[i + distance];
                ++right_count;
            }
        }
        if (left_count < 3 || right_count < 3)
            continue;
        const struct frame *frame = frames + (step * i) / FRAME_SAMPLES;
        const int *level = block_gain_db10[frame->voiced][frame->gain];
        const float nearby = fmaxf(left / left_count, right / right_count);
        const float emphasis = frame->voiced && level[0] > 135 && level[1] > 135 ? 1.22f : 1.0f;
        const float allowance = fmaxf(6500.0f * 6500.0f, nearby * 6.000f * emphasis);
        if (energy[i] <= allowance)
            continue;

        const float attenuation = 1.0f - fmaxf(0.740f, sqrtf(allowance / energy[i]));
        for (int distance = -4; distance <= 4; ++distance) {
            const float taper = 1.0f - .18f * abs(distance);
            gain[i + distance] = fminf(gain[i + distance], 1.0f - attenuation * taper);
        }
        affected = true;
    }
    if (!affected)
        return;

    for (int i = 0; i + 1 < regions; ++i) {
        if (gain[i] == 1.0f && gain[i + 1] == 1.0f)
            continue;
        for (int j = 0; j < step; ++j) {
            const float t = (float)j / step;
            const float blend = t * t * (3.0f - 2.0f * t);
            const float level = gain[i] + (gain[i + 1] - gain[i]) * blend;
            const int at = i * step + step / 2 + j;
            pcm[at] = (int16_t)lrintf(level * pcm[at]);
        }
    }
}

static void limit_packet_peaks(int16_t pcm[BLOCK_SAMPLES], int hop)
{
    for (int i = 1; i < BLOCK_SAMPLES - 1; ++i) {
        const int phase = i % hop;
        if (phase > 8 && phase < hop - 8)
            continue;
        const float before = pcm[i - 1], center = pcm[i], after = pcm[i + 1];
        const float left = center - before, right = center - after;
        const float rebound = fminf(fabsf(left), fabsf(right));
        if (left * right <= 0.0f || rebound < 220.0f || fabsf(before - after) > 0.65f * rebound)
            continue;
        const int first = i > 60 ? i - 60 : 0;
        const int last = i + 60 < BLOCK_SAMPLES ? i + 60 : BLOCK_SAMPLES - 1;
        float energy = 0.0f;
        for (int j = first + 1; j <= last; ++j) {
            const float slope = pcm[j] - pcm[j - 1];
            energy += slope * slope;
        }
        energy = fmaxf(256.0f, (energy - left*left - right*right) / (last - first - 2));
        /* Use a tighter threshold in the added three-sample margin. */
        const float allowed = (phase <= 5 || phase >= hop - 5 ? 5.10f : 4.45f) * sqrtf(energy);
        if (rebound > allowed)
            pcm[i] = (int16_t)lrintf(center - copysignf(rebound - allowed, left));
    }
}

bool rsvc600_decode(rsvc600_decoder *state, int16_t *pcm, const uint8_t *packet)
{
    struct rsvc600_decode_context *context = state->context;
    struct frame frames[FRAMES] = {0};
    int shape_width[FRAMES] = {0}, gain_width[FRAMES] = {0};
    if (!unpack_coarse_block(packet, frames, packet_mode, shape_width, gain_width))
        return false;
    for (int i = 0; i < FRAMES; ++i)
        synthesise_frame(&context->codec, pcm + i * FRAME_SAMPLES, frames + i,
                         shape_width, gain_width, i, packet_mode, SPECTRUM_PHASE_GRID,
                         &context->history, EXACT_NONE, NULL);
    limit_packet_peaks(pcm, context->codec.n_samp);
    soften_isolated_bursts(pcm, frames);
    limit_packet_join(pcm, context->packet_tail, context->have_packet_tail);
    memcpy(context->packet_tail, pcm + BLOCK_SAMPLES - 60, sizeof context->packet_tail);
    context->have_packet_tail = true;
    return true;
}
