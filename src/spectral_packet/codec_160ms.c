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
#include "../codec_core_700.h"
#include "../spectral/mbest.h"
#include "shape_20ms.h"
#include "extra_gain_tables.h"
#include "../600/shape_voicing_tables.h"
#include "../600/block_shape_tables.h"
#include "../600/block_refinement_tables.h"
#include "short_uv_shape.h"
#include "block_full_refinement_tables.h"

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

static const struct spectral_codebook *shape_books(const struct frame *frame, enum Allocation mode)
{
    return (mode == CONTROL || frame->full_shape ? shape_voicing_books : shape_block_books) +
           (frame->voiced ? 0 : 2);
}

#ifdef BLOCK_COMPACT_COARSE
#ifdef BLOCK_Q8_COARSE
typedef int16_t coarse_sample;
#else
typedef float coarse_sample;
#endif

static const coarse_sample *stored_coarse_row(const struct spectral_codebook *book, int index)
{
#ifdef BLOCK_Q8_COARSE
    const coarse_sample *bank = book->m == 512 ? shape_voicing_0 : shape_voicing_2;
    return bank + GRID * index;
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
        for (int k = 0; k < GRID; k++) {
            const float value = scale * endpoint[k];
            expanded[k] = 0.8f * value;
            expanded[GRID + k] = value;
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
        for (int row = 0; row < book->m; row++) {
            const coarse_sample *endpoint = stored_coarse_row(book, row);
            const float scale = coarse_scale(book, row);
            float error = 0.0f;
            for (int k = 0; k < GRID; k++) {
                const float midpoint = 0.8f * (scale * endpoint[k]);
                const float delta = midpoint - shape[k];
                error += delta * weights[k] * delta * weights[k];
            }
            if (error >= best->list[best->entries - 1].error)
                continue;
            for (int k = 0; k < GRID; k++) {
                const int j = GRID + k;
                const float delta = scale * endpoint[k] - shape[j];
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

#include "../600/learned_fine_tables.h"

static int learned_fine_bank(const struct frame *frame)
{
    return 2 * !frame->full_shape + !frame->voiced;
}

static const float *fine_codeword(const struct spectral_codebook *book, const struct frame *frame,
                                  enum Allocation mode, float expanded[SHAPE_DIM])
{
    const float *values = NULL;
    (void)mode;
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
#include "../600/block_joint_vectors.h"

static const float *joint_vector_book(const struct frame *frame, enum Allocation mode, int width)
{
    if (motion_refinement(mode)) {
        const int bank = 2 * frame->voiced + (frame->refinement_group - 1);
        return joint_motion_vectors[bank][width];
    }
    return joint_vectors[frame->voiced][width];
}

static int joint_vector_dimensions(enum Allocation mode)
{
    return subframe_refinement(mode) ? SUBFRAME_DIM : SHAPE_DIM + 2;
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
    rsvc1200_npp *state = &c2->npp_700c;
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
        rsvc1200_npp_process(&c2->npp_700c, pcm + offset);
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
            rsvc_spectral_post_filter_newamp1(anchors[i], c2->rate_K_sample_freqs_kHz, GRID, 1.5f);
        float base = gain[i];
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
    if (field == EXACT_PITCH && frame->voiced)
        pitch = exact->pitch;
    float wo[HOPS];
    int harmonic_count[HOPS], voiced[HOPS];
    rsvc_spectral_interp_Wo_v(wo, harmonic_count, voiced, c2->Wo_left, pitch, c2->voicing_left, frame->voiced);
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
        float synthesis_gain = 1.5f;
        if (recovery) {
            const float left_level = i < 2 ? c2->previous_gain : levels[0];
            const float level = (i & 1) ? 0.5f * (left_level + levels[i / 2]) : left_level;
            const float correction = receiver_gain(history, interpolation, level,
                                                   fmaxf(levels[0], levels[1]), model.voiced);
            if (correction > 0.0f)
                synthesis_gain *= POW10F(correction / 20.0f);
        }
        rsvc_synthesize_spectral_10ms(c2, pcm + i * c2->n_samp, &model, phase, synthesis_gain);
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

_Static_assert((int)BLOCK_SAMPLES == (int)RSVC700_SAMPLES &&
               (int)BLOCK_BYTES == (int)RSVC700_BYTES,
               "RSVC 700 packet geometry must match improved 700C");

static const enum Allocation packet_mode = COARSE_GAIN_PACKET_PREDICT_UNVOICED;

struct rsvc700_encode_context {
    rsvc_spectral_core codec;
    rsvc_pitch_state pitch_tracker;
    struct MBEST first, second;
    struct MBEST_LIST first_list[NEWAMP1_VQ_MBEST_DEPTH], second_list[1];
};

struct rsvc700_decode_context {
    rsvc_spectral_core codec;
    struct synthesis_history history;
};

bool rsvc700_encoder_init(rsvc700_encoder *state)
{
    state->context = NULL;
    struct rsvc700_encode_context *context = calloc(1, sizeof *context);
    if (!context)
        return false;
    if (!rsvc_spectral_core_init(&context->codec, &context->pitch_tracker)) {
        free(context);
        return false;
    }
    context->first = (struct MBEST){NEWAMP1_VQ_MBEST_DEPTH, context->first_list};
    context->second = (struct MBEST){1, context->second_list};
    for (int i = 0; i < context->first.entries; ++i)
        context->first_list[i].error = 1E32;
    context->second_list[0].error = 1E32;
    state->context = context;
    return true;
}

bool rsvc700_decoder_init(rsvc700_decoder *state)
{
    state->context = NULL;
    struct rsvc700_decode_context *context = calloc(1, sizeof *context);
    if (!context)
        return false;
    if (!rsvc_spectral_core_init(&context->codec, NULL)) {
        free(context);
        return false;
    }
    context->history.phase_state = UINT32_C(0x9e3779b9);
    state->context = context;
    return true;
}

void rsvc700_encoder_destroy(rsvc700_encoder *state)
{
    if (state->context) {
        rsvc_spectral_core_destroy(&state->context->codec);
        free(state->context);
        state->context = NULL;
    }
}

void rsvc700_decoder_destroy(rsvc700_decoder *state)
{
    if (state->context) {
        rsvc_spectral_core_destroy(&state->context->codec);
        free(state->context);
        state->context = NULL;
    }
}

void rsvc700_encode(rsvc700_encoder *state, uint8_t *packet, const int16_t *pcm)
{
    struct rsvc700_encode_context *context = state->context;
    short input[BLOCK_SAMPLES];
    memcpy(input, pcm, sizeof input);
    encode_coarse_block(&context->codec, packet, input, packet_mode,
                        &context->first, &context->second, NULL, 0);
}

bool rsvc700_decode(rsvc700_decoder *state, int16_t *pcm, const uint8_t *packet)
{
    struct rsvc700_decode_context *context = state->context;
    struct frame frames[FRAMES] = {0};
    int shape_width[FRAMES] = {0}, gain_width[FRAMES] = {0};
    if (!unpack_coarse_block(packet, frames, packet_mode, shape_width, gain_width))
        return false;
    for (int i = 0; i < FRAMES; ++i)
        synthesise_frame(&context->codec, pcm + i * FRAME_SAMPLES, frames + i,
                         shape_width, gain_width, i, packet_mode, SPECTRUM_PHASE_GRID,
                         &context->history, EXACT_NONE, NULL);
    return true;
}
